"""The precipitation that DHSVM should get from the weather of a case
(casewright/report/rain.py)."""

from types import SimpleNamespace

import numpy as np
import pytest
from rasterio.crs import CRS

from casewright.grid import RegularGrid
from casewright.report.rain import _rounded, for_dhsvm

HEIGHT = np.array([[500.0, 900.0, 1300.0], [600.0, 700.0, 2000.0]])
INSIDE = np.array([[1, 1, 1], [1, 1, 0]])       # the highest is outside
X, Y = np.array([130.0, 260.0]), np.array([170.0, 40.0])
ON = (0, 1), (1, 2)             # row and column of the cell of each
STATIONS = np.array([600.0, 1000.0])
FELL = np.array([[1.0, 2.0], [0.0, 0.4], [3.0, 0.0]])       # mm, by step


def case(interpolation="inverse_distance", needed=None, x=X, y=Y):
    """A basin of five cells and two stations."""
    grid = RegularGrid(CRS.from_epsg(32617), 0, 200, 100, 100, 2, 3)
    series, places = FELL, SimpleNamespace(x=x, y=y, elevation=STATIONS)
    if needed is not None:      # a grid, whose other cells have no number
        series = np.full((3, *needed.shape), np.nan)
        series[:, needed] = FELL
    return SimpleNamespace(
        grid=grid, fields={
            "basin_mask": SimpleNamespace(values=INSIDE),
            "elevation": SimpleNamespace(values=HEIGHT.astype("float32"))},
        forcing=SimpleNamespace(
            values={"precipitation": series}, needed=needed,
            interpolation=interpolation, points=lambda crs: places))


def by_hand(rate, nearest=False, on=ON):
    """As DHSVM does it: in every step and cell of the basin, the mean of the
    stations, each with what falls there at the height of the cell. A station
    lies on a cell. It is alone there, and elsewhere it has a whole number up
    to 255 as its weight."""
    total = 0
    for row, col in zip(*np.nonzero(INSIDE)):
        square = [(row - a) ** 2 + (col - b) ** 2 for a, b in on]
        if nearest or 0 in square:      # the first of several
            weight = [n == square.index(min(square)) for n in range(len(on))]
        else:
            whole = sum(1 / d for d in square)
            weight = [int(255 / d / whole + 0.5) for d in square]
        for step in FELL:
            total += sum(w * rain * (1 + rate * (HEIGHT[row, col] - z))
                         for w, rain, z in zip(weight, step, STATIONS)
                         ) / sum(weight)
    return total / INSIDE.sum()


@pytest.mark.parametrize("rate", [0, 0.0006, -0.0006])
@pytest.mark.parametrize("kind", ["inverse_distance", "nearest"])
def test_the_mean_of_the_basin(rate, kind):
    assert for_dhsvm(case(kind), rate) == pytest.approx(
        by_hand(rate, kind == "nearest"), rel=1e-12)


def test_a_weight_has_one_byte():
    """In the first cell the squares of the distances are 1 and 5, the shares
    5/6 and 1/6, and in one byte 212.5 and 42.5, which are rounded up."""
    first = [213 / 256, 1, 1 / 2, 2 / 3, 1 / 2]     # of the first station
    one, other = FELL.sum(axis=0)
    assert for_dhsvm(case(), 0) == pytest.approx(np.mean(
        [part * one + (1 - part) * other for part in first]), rel=1e-12)


@pytest.mark.parametrize("kind", ["inverse_distance", "nearest"])
def test_two_stations_on_one_cell(kind):
    """There the second one does not count."""
    x, y = np.array([130.0, 110.0]), np.array([170.0, 110.0])
    assert for_dhsvm(case(kind, x=x, y=y), 0.0006) == pytest.approx(
        by_hand(0.0006, kind == "nearest", on=((0, 1), (0, 1))), rel=1e-12)


@pytest.mark.parametrize("kind", ["inverse_distance", "nearest"])
def test_a_station_beside_the_grid(kind):
    x, y = np.array([-130.0, 260.0]), np.array([330.0, -40.0])
    assert for_dhsvm(case(kind, x=x, y=y), 0.0006) == pytest.approx(
        by_hand(0.0006, kind == "nearest", on=((-2, -2), (2, 2))), rel=1e-12)


def test_a_half_goes_away_from_nothing():
    assert _rounded(np.array([-1.5, -0.5, -0.4, 0.4, 0.5, 1.4, 2.5])
                    ).tolist() == [-2, -1, 0, 0, 1, 1, 3]


def test_a_grid_of_which_some_cells_serve_the_basin():
    needed = np.array([[False, True], [True, False]])
    assert for_dhsvm(case(needed=needed), 0.0006) == pytest.approx(
        by_hand(0.0006), rel=1e-12)


def test_where_nothing_would_be_left():
    """DHSVM goes on with 0 where the rate takes more away than there is, and
    the sum of the time does not follow from those of the stations."""
    # the highest cell of the basin, 1300 m, above the lowest station, 600 m
    assert for_dhsvm(case(), -1 / 701) is not None
    assert for_dhsvm(case(), -1 / 699) is None
    # the lowest one, 500 m, below the highest station, 1000 m
    assert for_dhsvm(case(), 1 / 501) is not None
    assert for_dhsvm(case(), 1 / 499) is None
