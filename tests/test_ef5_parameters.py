"""EF5's parameters: from the case, from a raster, or as a number."""

from dataclasses import replace
from datetime import timedelta

import numpy as np
import pandas as pd
import pytest
import rasterio
from rasterio.crs import CRS
from rasterio.transform import from_origin

from casewright.config import Ef5Options, Raster
from casewright.ef5.parameters import (cell_slopes, ef5_slopes,
                                       make_parameters, overfull)
from casewright.ef5.settings import DERIVED, PARAMETERS, parameters_of
from casewright.ef5.terrain import EF5Error
from casewright.grid import RegularGrid
from casewright.standard_case import (Field, Network, Soil, SoilClass,
                                      StandardCase, Vegetation,
                                      VegetationClass)

UTM = CRS.from_epsg(32617)
# A hollow of nine cells of 10 m that drains south in its middle column. The
# last two cells of that column are the channel, cut into the soil by 1.4 and
# 1.9 m; the cell in the south-east corner is outside the basin.
ELEVATION = np.array([[130.9, 121.2, 125.0], [118.6, 110.5, 114.3],
                      [109.9, 110.1, 140.0]], dtype="float32")
DIRECTION = np.array([[2, 4, 8], [1, 4, 16], [1, 4, 255]], dtype="uint8")
SOIL = np.array([[1, 1, 2], [1, 1, 2], [2, 2, 1]], dtype="uint8")
PLANTS = np.array([[1, 1, 1], [1, 1, 1], [2, 2, 2]], dtype="uint8")
DEPTH = np.array([[2, 2, 2], [2, 1.5, 2], [2, 2, 2]], dtype="float32")
LAYERS = (0.3, 0.7)
LOAM = {"porosity": [0.45, 0.40], "field_capacity": [0.25, 0.20],
        "wilting_point": [0.10, 0.08], "pore_size_distribution": [0.2, 0.25],
        "vertical_conductivity": [1e-5, 1e-6], "lateral_conductivity": 1e-4,
        "exponential_decrease": 2.0}
SAND = {"porosity": [0.40, 0.35], "field_capacity": [0.10, 0.10],
        "wilting_point": [0.04, 0.02], "pore_size_distribution": [0.5, 0.5],
        "vertical_conductivity": [5e-5, 5e-5], "lateral_conductivity": 2e-4,
        "exponential_decrease": 0.0}
DERIVABLE = ("wm", "b", "fc", "under", "leaki", "alpha", "beta", "alpha0")
GIVEN = {"wm": 120.0, "b": 4.0, "im": 5.0, "ke": 0.9, "fc": 20.0,
         "iwu": 100.0, "under": 1e-4, "leaki": 1.0, "alpha": 0.5,
         "beta": 0.6, "alpha0": 2.0}
SNOW = {"uadj": 0.05, "mbase": 0.0, "mfmax": 1.2, "mfmin": 0.4, "tipm": 0.2,
        "nmf": 0.15, "plwhc": 0.04, "scf": 1.0}
AT = {(row, col): i for i, (row, col) in enumerate(
    (row, col) for row in range(3) for col in range(3)
    if (row, col) != (2, 2))}
HOUR = timedelta(hours=1)
DIAGONAL = 10 * 2 ** 0.5        # m, from one cell to the next


def hollow(**fields):
    grid = RegularGrid(UTM, 5e5, 4e6, 10.0, 10.0, 3, 3)
    mask = np.ones((3, 3), dtype="uint8")
    mask[2, 2] = 0
    made = {"basin_mask": mask, "elevation": ELEVATION,
            "flow_direction": DIRECTION, "soil_class": SOIL,
            "soil_depth": DEPTH, "vegetation_class": PLANTS, **fields}
    return StandardCase(
        name="hollow", grid=grid, sources={},
        fields={k: Field(v.copy(), ("dem",)) for k, v in made.items()},
        network=Network(
            reaches=pd.DataFrame({
                "reach_id": [7], "downstream_id": [0], "slope": [0.04],
                "width": [2.0], "manning_n": [0.05]}),
            channel_cells=pd.DataFrame({
                "reach_id": [7, 7], "sequence": [0, 1], "row": [1, 2],
                "col": [1, 1], "cut_depth": [1.4, 1.9]}),
            outlets=pd.DataFrame({"reach_id": [7], "row": [2], "col": [1]}),
            sources=("dem",), method="D8"),
        soil=Soil(LAYERS, (SoilClass("loam", LOAM, {}),
                           SoilClass("sand", SAND, {}))),
        vegetation=Vegetation("2016-01-01", (
            VegetationClass("forest", (), {}, {}),
            VegetationClass("meadow", (), {}, {}))))


def made(case=None, roughness=None, step=HOUR, snow="none", **parameters):
    """The parameters as EF5 gets them, with those of GIVEN for the rest, and
    of SNOW where there is some."""
    given = GIVEN if snow == "none" else {**GIVEN, **SNOW}
    return make_parameters(case or hollow(), Ef5Options(
        parameters={**given, **parameters}, roughness=roughness, snow=snow),
        step)


def refused(*said, **more):
    with pytest.raises(EF5Error) as exc:
        made(**more)
    for text in said:
        assert text in str(exc.value)


# ------------------------------ numbers --------------------------------
def test_numbers_go_through():
    found = made()
    assert list(found) == ["WM", "B", "IM", "KE", "FC", "IWU", "UNDER",
                           "LEAKI", "TH", "ISU", "ALPHA", "BETA", "ALPHA0"]
    assert {k: v.number for k, v in found.items() if k not in (
        "TH", "ISU")} == {k.upper(): v for k, v in GIVEN.items()}
    assert [k for k, v in found.items() if v.grid is not None] == ["TH"]
    # never anything else: its unit is not that of its name
    assert found["ISU"].number == 0


@pytest.mark.parametrize("of_a_channel, of_others", [(6, 1), (1, 2e7)])
def test_the_channels_of_ef5_are_those_of_the_network(of_a_channel,
                                                      of_others):
    """EF5 makes a cell a channel where more cells than TH drain. With the
    network of GRASS a channel cell may have fewer of them than others."""
    found = made()["TH"]
    channel = np.zeros(8, dtype=bool)
    channel[[AT[1, 1], AT[2, 1]]] = True
    cells = np.where(channel, of_a_channel, of_others)
    assert ((cells > found.number * found.grid.astype("float32"))
            == channel).all()


# ------------------------- derived from the case -----------------------
def test_what_the_soil_gives():
    found = made(wm=DERIVED, b=DERIVED, fc=DERIVED)
    loam, sand = AT[0, 0], AT[0, 2]
    # 0.3 m of 0.15 and 0.7 m of 0.12; 0.3 m of 0.06 and 0.7 m of 0.08
    assert found["WM"].grid[[loam, sand]] == pytest.approx([129, 74])
    # 1 / 0.2 over 0.3 m and 1 / 0.25 over 0.7 m
    assert found["B"].grid[[loam, sand]] == pytest.approx([4.3, 2.0])
    # one below the other: 1 m / (0.3 m / 0.036 m/h + 0.7 m / 0.0036 m/h)
    assert found["FC"].grid[[loam, sand]] == pytest.approx(
        [1000 / (0.3 / 0.036 + 0.7 / 0.0036), 180])
    for name in ("WM", "B", "FC"):
        assert found[name].number == 1
        assert found[name].grid.shape == (8,)
        assert found[name].grid[AT[2, 0]] == found[name].grid[sand]


def test_what_a_thicker_soil_gives():
    """Twice as much water, and the same rate and curve."""
    case = hollow()
    case.soil = replace(case.soil, layers=tuple(2 * v for v in LAYERS))
    thin, thick = (made(of, wm=DERIVED, b=DERIVED, fc=DERIVED)
                   for of in (hollow(), case))
    for name, times in (("WM", 2), ("B", 1), ("FC", 1)):
        assert thick[name].grid == pytest.approx(times * thin[name].grid)


def test_what_the_channels_give():
    """A wide channel after Manning: at 0.5 m3/s this one of 2 m, with the
    roughness 0.05 and the slope 0.04, is 0.19 m deep."""
    found = made(alpha=DERIVED, beta=DERIVED)
    alpha, beta = found["ALPHA"].grid[AT[1, 1]], found["BETA"].number
    assert found["ALPHA"].number == 1 and found["BETA"].grid is None
    area = alpha * 0.5 ** beta
    assert 1 / 0.05 * area * (area / 2) ** (2 / 3) * 0.04 ** 0.5 == \
        pytest.approx(0.5)
    assert area / 2 == pytest.approx(0.19, abs=0.005)
    # the others have no channel; EF5 uses none of these, but reads all
    hillside = np.delete(found["ALPHA"].grid, [AT[1, 1], AT[2, 1]])
    assert (hillside == 1).all()


def test_the_slope_of_a_cell():
    """The drop to the next cell over the distance, however small it is."""
    case = hollow()
    slope = cell_slopes(case)
    assert slope[AT[0, 0]] == pytest.approx(20.4 / DIAGONAL)
    assert slope[AT[0, 1]] == pytest.approx(10.7 / 10)
    assert slope[AT[1, 1]] == pytest.approx(0.4 / 10, rel=1e-5)
    assert slope[AT[2, 1]] == pytest.approx(1 / 10)         # the outlet


def test_the_slope_that_ef5_takes():
    """EF5 cuts the elevations to whole metres before it takes the
    difference, and takes 1 m where that is less."""
    slope = ef5_slopes(hollow())
    assert slope[AT[0, 0]] == pytest.approx(20 / DIAGONAL)
    assert slope[AT[0, 1]] == pytest.approx(11 / 10)
    assert slope[AT[1, 0]] == pytest.approx(8 / 10)
    assert slope[AT[1, 1]] == pytest.approx(1 / 10)         # 0.4 m
    assert slope[AT[2, 0]] == pytest.approx(1 / 10)         # up by 0.2 m
    assert slope[AT[2, 1]] == pytest.approx(1 / 10)         # the outlet


# The way of the water through all cells of the hollow, one after the other.
WAY = [(0, 0), (0, 1), (0, 2), (1, 2), (1, 1), (1, 0), (2, 0), (2, 1)]


def one_way(heights, **channel):
    """The hollow with other heights, along WAY. Each cell drains into the
    next, 10 m from there, and the last is the channel, with ``channel`` for
    the rest of its columns."""
    elevation, codes = np.full((3, 3), 999.0), DIRECTION.copy()
    codes[0], codes[1] = (1, 1, 4), (4, 16, 16)
    for (row, col), height in zip(WAY, heights, strict=True):
        elevation[row, col] = height
    case = hollow(elevation=elevation, flow_direction=codes)
    return replace(case, network=replace(
        case.network, channel_cells=pd.DataFrame(
            {"reach_id": [7], "sequence": [0], "row": [2], "col": [1],
             **{name: [value] for name, value in channel.items()}})))


@pytest.mark.parametrize("heights, drops, cells", [
    # a flat, which ends with a drop of 3 m
    ([20, 10, 10, 10, 7, 6, 5, 4], [10, 3, 3, 3, 1, 1, 1, 1],
     [1, 3, 2, 1, 1, 1, 1, 1]),
    # a pit: the first cell that is lower is 1 cm below it
    ([14, 12, 7, 9, 8, 6.99, 5, 4], [2, 5, 0.01, 1, 1.01, 1.99, 1, 1],
     [1, 1, 3, 1, 1, 1, 1, 1]),
    # a flat down to the channel, which is cut into it by 2 m
    ([20, 19, 10, 10, 10, 10, 10, 10], [1, 9, 2, 2, 2, 2, 2, 1],
     [1, 1, 5, 4, 3, 2, 1, 1]),
    # The channel is lower than the flat. Its bed ends the way, but the cell
    # beside it falls to its surface and goes by that.
    ([20, 19, 18, 17, 10, 10, 10, 9.5], [1, 1, 1, 7, 2.5, 2.5, 0.5, 1],
     [1, 1, 1, 1, 3, 2, 1, 1]),
    # The bed of the channel is not lower either, and the basin ends there:
    # 1 m over the whole way.
    ([20, 19, 18, 17, 16, 15, 10, 12], [1, 1, 1, 1, 1, 5, 1, 1],
     [1, 1, 1, 1, 1, 1, 2, 1])])
def test_the_slope_on_a_flat_and_in_a_pit(heights, drops, cells):
    """The drop to the first cell on the way that is lower, over the length
    of that way. A channel ends it, and counts with its bed."""
    slope = cell_slopes(one_way(heights, cut_depth=2.0))
    found = [slope[AT[cell]] for cell in WAY]
    assert found == pytest.approx(np.divide(drops, cells) / 10, rel=1e-4)


def test_the_way_across_a_corner_is_longer():
    """Each step on the way down has its own length."""
    elevation, codes = ELEVATION.copy(), DIRECTION.copy()
    elevation[0] = 121.0
    codes[0, :2] = 1            # east, and from there south-west
    slope = cell_slopes(hollow(elevation=elevation, flow_direction=codes))
    fall = 121.0 - (110.5 - 1.4)
    assert slope[AT[0, 0]] == pytest.approx(fall / (20 + DIAGONAL), rel=1e-4)
    assert slope[AT[0, 1]] == pytest.approx(fall / (10 + DIAGONAL), rel=1e-4)


@pytest.mark.parametrize("level, cells", [(1, "1 level cell "),
                                          (2, "2 level cells ")])
def test_the_slope_down_to_a_channel_without_a_bed(level, cells):
    """Only where the way of a cell ends there does the bed matter."""
    falls = [20, 19, 18, 17, 16, 15, 14, 13]
    assert cell_slopes(one_way(falls)) == pytest.approx(0.1)
    with pytest.raises(EF5Error) as exc:
        cell_slopes(one_way(falls[:7 - level] + [13] * (level + 1)))
    assert f"from {cells}" in str(exc.value)
    assert "Give soil.depth" in str(exc.value)


def test_the_slope_where_the_water_leaves_the_basin():
    """What lies beyond is not known. EF5 takes 1 m over the side of a cell,
    and so does this."""
    codes = DIRECTION.copy()
    codes[0, 1] = 128           # north-east, out of the grid
    for slopes in cell_slopes, ef5_slopes:
        assert slopes(hollow(flow_direction=codes))[AT[0, 1]] == \
            pytest.approx(0.1)


@pytest.mark.parametrize("fall", [0.3, 0.05, 3.0])
def test_a_slope_that_is_the_same_everywhere(fall):
    """A hillside of 1%, say, has 0.3 m between two cells of 30 m. With the
    1 m of EF5 its interflow would be three times as fast as Darcy says."""
    elevation = 100 - fall * np.array([[0, 1, 0], [1, 2, 1], [2, 3, 9]])
    slope = cell_slopes(hollow(elevation=elevation))
    straight = [AT[0, 1], AT[1, 0], AT[1, 1], AT[1, 2], AT[2, 0]]
    assert slope[straight] == pytest.approx(fall / 10, rel=1e-6)


def test_ef5_reads_the_elevation_with_three_decimals():
    elevation = ELEVATION.copy()
    elevation[0, 1] = 119.99996
    slope = ef5_slopes(hollow(elevation=elevation))
    assert slope[AT[0, 1]] == pytest.approx(10 / 10)


def test_what_the_hillside_gives():
    found = made(alpha0=DERIVED, roughness=0.1)["ALPHA0"]
    # 0.004 m2/s down a slope of 1.07
    depth = found.grid[AT[0, 1]] * 0.004 ** 0.6
    assert 1 / 0.1 * depth ** (5 / 3) * 1.07 ** 0.5 == pytest.approx(0.004)
    found = made(alpha0=DERIVED,
                 roughness={"meadow": 0.3, "forest": 0.1})["ALPHA0"]
    slope = cell_slopes(hollow())
    n = np.array([0.1] * 6 + [0.3] * 2)
    assert found.grid == pytest.approx((n / slope ** 0.5) ** 0.6)


# m, from the middle of a cell to that of the next one
LENGTH = np.array([DIAGONAL, 10, DIAGONAL, 10, 10, 10, 10, 10])


def darcy(case):
    """How fast the interflow of three cells is, m/s."""
    slope = cell_slopes(case)
    return {
        # loam, 2 m deep: the mean of its conductivity over the depth, as
        # DHSVM lets it fall, is 1e-4 (1 - exp(-4)) / 4; 0.2 of it can drain
        AT[0, 1]: 1e-4 * (1 - np.exp(-4)) / 4 * 1.07 / 0.2,
        # 1.5 m deep
        AT[1, 1]: 1e-4 * (1 - np.exp(-3)) / 3 * slope[AT[1, 1]] / 0.2,
        # sand does not become tighter with depth; 0.3 of the first layer can
        # drain and 0.25 of what is below, 1.7 m of 2 m
        AT[0, 2]: 2e-4 * slope[AT[0, 2]] / (0.3 * 0.15 + 0.25 * 0.85)}


def moves(found, case):
    """How far what leaves a cell goes in a second, and the share that
    leaves it in a step: EF5 multiplies UNDER with the root of its own
    slope (KinematicRoute.cpp:302-303, 518-526)."""
    under, leaki = (found[name].number * found[name].grid.astype("float32")
                    for name in ("UNDER", "LEAKI"))
    return under * ef5_slopes(case) ** 0.5, leaki


def test_interflow_moves_as_fast_as_darcy_says():
    case = hollow()
    speed, share = moves(made(under=DERIVED, leaki=DERIVED), case)
    for cell, wanted in darcy(case).items():
        assert speed[cell] * share[cell] == pytest.approx(wanted, rel=1e-6)


@pytest.mark.parametrize("step", [timedelta(minutes=5), HOUR, 3 * HOUR])
def test_interflow_is_as_fast_beside_a_channel(step):
    """All that leaves a cell is in the next one after a step, if that is a
    channel, however slow it is (KinematicRoute.cpp:541-592). So of the water
    in a cell only as much may leave as Darcy's speed brings to the next."""
    case, seconds = hollow(), step.total_seconds()
    speed, share = moves(made(under=DERIVED, leaki=DERIVED, step=step), case)
    for cell, wanted in darcy(case).items():
        assert share[cell] == pytest.approx(
            wanted * seconds / LENGTH[cell], rel=0.002)
    # What leaves a cell is not yet across at the end of the step. If it
    # were, EF5 would take some of it one cell further, and all of it if
    # that is a channel.
    late = LENGTH / speed / seconds
    assert (late > 1.0001).all() and (late < 1.002).all()


def test_interflow_that_crosses_a_cell_in_less_than_a_step():
    """All of it leaves, and goes as far as its speed takes it."""
    case, step = hollow(), timedelta(days=5)
    speed, share = moves(made(under=DERIVED, leaki=DERIVED, step=step), case)
    quick = [cell for cell, wanted in darcy(case).items()
             if wanted * step.total_seconds() > LENGTH[cell]]
    assert quick == [AT[0, 1], AT[0, 2]]
    for cell in quick:
        assert share[cell] == 1
        assert speed[cell] == pytest.approx(darcy(case)[cell], rel=1e-6)
    # the third is slower than that
    assert share[AT[1, 1]] < 1


# ----------------------- more than the soil can hold ------------------
def deep_hollow():
    """The hollow with its last cell alone for a channel: five cells drain
    into the one in the middle, and that into the channel."""
    case = hollow(drainage_area=100 * np.array(
        [[1, 1, 1], [1, 6, 1], [1, 8, np.nan]]))
    network = replace(case.network, channel_cells=pd.DataFrame(
        {"reach_id": [7], "sequence": [0], "row": [2], "col": [1],
         "cut_depth": [1.9]}))
    return replace(case, network=network)


def test_interflow_for_which_the_soil_has_no_room():
    """What leaves a cell is a share of what is in it. So where more comes
    in than leaves a full soil, EF5's store goes above that."""
    case = deep_hollow()
    found = made(case, under=DERIVED, leaki=DERIVED)
    # 0.2 of the 1.5 m of loam in the middle can fill, and six cells drain
    # through it; mm/h
    most = darcy(case)[AT[1, 1]] * 0.2 * 1.5 / LENGTH[AT[1, 1]] / 6 * 3.6e6
    assert most == pytest.approx(0.114, abs=0.001)
    assert overfull(case, found, HOUR, most / 1.01) == 0
    assert overfull(case, found, HOUR, 1.01 * most) == 1
    # the channel is no store, though more drains through it
    assert overfull(case, found, HOUR, 2.0) == 1
    # with a longer step a greater share leaves, and more comes in
    found = made(case, under=DERIVED, leaki=DERIVED, step=3 * HOUR)
    assert overfull(case, found, 3 * HOUR, most / 1.01) == 0
    assert overfull(case, found, 3 * HOUR, 1.01 * most) == 1


@pytest.mark.parametrize("under, leaki, rain, cells", [
    (1e-9, 0.5, 1.0, 5),        # the two beside the channel give it half
    (1e-9, 0.0, 1.0, 7), (1e-9, 0.0, 0.0, 0),
    (1000.0, 1.0, 1.0, 0),      # all is in the channel after a step
    (1000.0, 0.5, 1.0, 0), (1000.0, 0.001, 1.0, 7),
    # 0.59, 0.60, 0.64, 0.68 and 0.76 mm/h can go on from the other five, by
    # the root of the slope that EF5 has
    (1e-5, 0.5, 0.66, 3)])
def test_interflow_with_the_numbers_of_a_user(under, leaki, rain, cells):
    case = deep_hollow()
    found = made(case, under=under, leaki=leaki)
    assert overfull(case, found, HOUR, rain) == cells


@pytest.mark.parametrize("lacks", ["soil", "soil_class", "soil_depth"])
def test_interflow_over_a_soil_that_is_not_known(lacks):
    case = deep_hollow()
    if lacks == "soil":
        case = replace(case, soil=None)
    else:
        del case.fields[lacks]
    assert overfull(case, made(case), HOUR, 1.0) is None


def test_what_a_parameter_comes_from_is_said():
    found = made(**dict.fromkeys(DERIVABLE, DERIVED), roughness=0.1)
    for name in DERIVABLE:
        assert found[name.upper()].how.startswith("derived: ")
    assert "field capacity" in found["WM"].how
    assert "Manning" in found["ALPHA0"].how and "0.1" in found["ALPHA0"].how
    # m a day, the slowest and the fastest
    speed, share = moves(found, hollow())
    day = 86400 * speed * share
    assert f"{day.min():.3g} to {day.max():.3g} m a day" in found["UNDER"].how
    assert "a step of 1:00:00" in found["LEAKI"].how
    assert found["IM"].how == "configuration"


# ------------------------------ mistakes -------------------------------
def test_a_soil_that_gives_no_usable_value():
    case = hollow()
    full = {**LOAM, "field_capacity": [0.45, 0.40]}
    case.soil = replace(case.soil, classes=(
        SoilClass("loam", full, {}), case.soil.classes[1]))
    refused("under", "loam", "porosity", case=case, under=DERIVED,
            leaki=DERIVED)
    dry = {**LOAM, "wilting_point": LOAM["field_capacity"]}
    case.soil = replace(case.soil, classes=(
        SoilClass("loam", dry, {}), case.soil.classes[1]))
    refused("wm", "from 0 to 74", "1 to 5000 mm", case=case, wm=DERIVED)


def test_roughness_of_the_classes_of_the_basin():
    refused("overland_manning_n", "meadow", alpha0=DERIVED,
            roughness={"forest": 0.1})
    # a class that no cell of the basin has needs none
    plants = PLANTS.copy()
    plants[2, :2] = 1
    made(hollow(vegetation_class=plants), alpha0=DERIVED,
         roughness={"forest": 0.1})
    refused("overland_manning_n", "forrest", alpha0=DERIVED,
            roughness={"forrest": 0.1, "forest": 0.1, "meadow": 0.3})


@pytest.mark.parametrize("lacks, parameter, said", [
    ("soil", "wm", "soil"), ("soil_depth", "under", "soil depth"),
    ("soil_depth", "leaki", "soil depth"),
    ("network", "alpha", "network"), ("width", "alpha", "width")])
def test_a_case_that_lacks_what_a_parameter_comes_from(lacks, parameter,
                                                       said):
    case = hollow()
    if lacks == "soil_depth":
        del case.fields["soil_depth"]
    elif lacks == "width":
        del case.network.reaches["width"]
    else:
        setattr(case, lacks, None)
    refused(said, case=case, **{parameter: DERIVED})


# ------------------------------ rasters --------------------------------
def raster(path, values, cell=10.0, west=5e5, north=4e6, nodata=-9999,
           crs=UTM):
    values = np.asarray(values, dtype="float32")
    with rasterio.open(path, "w", driver="GTiff", dtype="float32", count=1,
                       height=values.shape[0], width=values.shape[1],
                       crs=crs, transform=from_origin(west, north, cell, cell),
                       nodata=nodata) as dst:
        dst.write(values, 1)
    return path


def test_a_raster_of_the_user(tmp_path):
    values = np.arange(9.0).reshape(3, 3) + 50
    path = raster(tmp_path / "wm.tif", values)
    found = made(wm=Raster(path, 1.0))["WM"]
    assert found.number == 1
    assert found.grid.tolist() == values.ravel()[:8].tolist()
    assert "wm.tif" in found.how
    # EF5 multiplies the grid with the number
    found = made(wm=Raster(path, 2.0))["WM"]
    assert found.number == 2
    assert found.grid.tolist() == values.ravel()[:8].tolist()
    # on a grid of its own: a cell takes the value at its middle
    path = raster(tmp_path / "coarse.tif", [[60, 70], [80, 90]], cell=16)
    assert made(wm=Raster(path, 1.0))["WM"].grid.tolist() == [
        60, 60, 70, 60, 60, 70, 80, 80]


def test_a_nought_in_a_raster_stays_one(tmp_path):
    """EF5 reads 0 in a grid as 0.01."""
    path = raster(tmp_path / "im.tif", [[0, 50, 100]] * 3)
    found = made(im=Raster(path, 1.0))["IM"]
    # it takes a grid as shares, not as %
    assert found.number == 0.01
    assert found.grid[1] == 50 and 0 < found.grid[0] < 1e-6
    refused("wm", "from 0 to", wm=Raster(path, 1.0))


def test_a_raster_that_cannot_be_used(tmp_path):
    values = np.full((3, 3), 50.0)
    values[0, 0] = -9999
    path = raster(tmp_path / "gap.tif", values)
    refused("wm", "gap.tif", "1 cell of the basin", wm=Raster(path, 1.0))
    # a cell without a value outside the basin is no matter
    values = np.full((3, 3), 50.0)
    values[2, 2] = -9999
    made(wm=Raster(raster(tmp_path / "out.tif", values), 1.0))
    path = raster(tmp_path / "far.tif", np.full((3, 3), 50.0), west=9e5)
    refused("wm", "8 cells of the basin", wm=Raster(path, 1.0))
    # metres in place of mm; the factor puts it right
    path = raster(tmp_path / "metres.tif", np.full((3, 3), 0.12))
    refused("wm", "metres.tif", "0.12 to 0.12", "1 to 5000 mm",
            wm=Raster(path, 1.0))
    made(wm=Raster(path, 1000.0))
    path = raster(tmp_path / "nowhere.tif", np.full((3, 3), 50.0), crs=None)
    refused("names no coordinate system", wm=Raster(path, 1.0))


# ------------------------------ the snow -------------------------------
def test_the_parameters_of_the_snow():
    found = made(snow="snow17")
    without = made()
    assert list(found) == [*without, "UADJ", "MBASE", "MFMAX", "MFMIN",
                           "TIPM", "NMF", "PLWHC", "SCF"]
    for name, value in SNOW.items():
        assert found[name.upper()].number == value
        assert found[name.upper()].grid is None
    # they change none of the others, and are never made from the case
    assert [found[name].number for name in without] == [
        item.number for item in without.values()]
    assert not any(PARAMETERS[name].derivable for name in SNOW)


def test_melt_factors_that_differ_from_cell_to_cell(tmp_path):
    values = np.array([[0.3, 0.4, 0.5]] * 3)
    least = Raster(raster(tmp_path / "least.tif", values), 1.0)
    found = made(snow="snow17", mfmin=least)
    assert found["MFMIN"].grid == pytest.approx(values.ravel()[:8])
    # the same everywhere all year is possible, but not the most in December
    made(snow="snow17", mfmin=least, mfmax=least)
    values[1, 1] = 1.3
    values[2, 2] = 5            # outside the basin
    path = raster(tmp_path / "most.tif", values)
    refused("mfmin is above mfmax", snow="snow17", mfmin=Raster(path, 1.0))
    values[1, 1] = 1.2
    made(snow="snow17", mfmin=Raster(raster(tmp_path / "a.tif", values), 1.0),
         mfmax=1.21)


def test_the_table_of_the_parameters():
    assert list(parameters_of(snow=False)) == list(GIVEN)
    assert list(parameters_of(snow=True)) == list(PARAMETERS) == [
        *GIVEN, *SNOW]
    assert [name for name, item in PARAMETERS.items()
            if item.derivable] == list(DERIVABLE)
    for name, item in PARAMETERS.items():
        assert item.problem({**GIVEN, **SNOW}[name]) is None
        assert item.problem(item.highest * 1.1) and item.problem(-1)
        assert item.units in item.problem(-1) or item.units == "1"
