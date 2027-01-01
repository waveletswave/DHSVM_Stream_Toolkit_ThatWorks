"""The precipitation that DHSVM should get from the weather of a case.

A cell takes the mean of the stations, each with its weight, and what fell at
a station grows or shrinks with the height from there to the cell (source, at
e6f333d: MakeLocalMetData.c:235-250, LapseT.c:68-80):

    P = sum(w_i P_i (1 + L (z - z_i)))

with ``L``, the precipitation lapse rate of the input file. So the sum of the
whole time follows from the sums of the stations, as long as nothing in the
brackets is below 0, where DHSVM takes 0.

DHSVM puts a station on the cell that has it and takes the distances from cell
to cell (InitMetSources.c:182-183). There the station is alone, the first one
if there are several. Elsewhere it has a weight of one byte
(CalcWeights.c:114-138), and of stations that are equally near the first is
the nearest one (147-175). All of that is done here too. What is left is that
DHSVM adds up in numbers of 4 bytes, first the cells of each step
(Aggregate.c:83) and then the steps (MassBalance.c:81-89). In the runs of T19,
with up to 55,000 cells, that made 0.0012% at most in a year or more, and less
than 0.001 mm in 1 to 30 days.

It can make much more where there are many cells and all get the same. Each
partial sum is rounded by half a step at most, which is 2^-24 of it, and always
to the same side as long as the step is the same. For n like numbers that comes
to n x 2^-25 of their sum: 0.2% with 55,000 cells, 2.3% with 780,000. An even
storm of 100 mm over so many cells is 98.93 mm in the sum of DHSVM
(docs/audit/mass_error_2026_12_31.md). What the sum lacks then is missing in
its balance as well.
"""

import numpy as np

from casewright.forcing import needed_cells

SHARE, LEAST = 0.1, 0.05        # %, mm: how far the two may be apart
OF_EACH = 2.0 ** -25            # of a sum, for each number that is added
WRITTEN = 0.0005                # mm, half of the last digit in the balance
BYTE = 255
BLOCK = 20_000_000              # numbers that are in memory at a time


def near(got, asked):
    """Whether DHSVM ``got`` what it should, mm, but for its rounding."""
    return abs(got - asked) <= max(LEAST, asked * SHARE / 100)


def most(asked, cells, steps):
    """How far the sum of DHSVM can be off for its rounding, mm, if so much
    came in, and as much in each cell. Where the cells that come first, those
    of the north, get more than the others, it can be up to twice as far
    (docs/plan/PLAN.md, section 7)."""
    return asked * (cells + steps) * OF_EACH + WRITTEN


def for_dhsvm(case, rate):
    """The mean of the basin over the whole time, mm, with the lapse
    ``rate``, 1/m. None where DHSVM could have come to less than nothing."""
    forcing, grid = case.forcing, case.grid
    points = forcing.points(grid.crs)
    rows, cols = np.nonzero(case.fields["basin_mask"].values == 1)
    height = case.fields["elevation"].values[rows, cols].astype("float64")
    base = np.asarray(points.elevation, "float64")
    up, down = height.max() - base.min(), height.min() - base.max()
    if 1 + min(rate * up, rate * down) < 0:
        return None
    total = forcing.values["precipitation"].sum(axis=0, dtype="float64")
    if forcing.needed is not None:
        total = total[forcing.needed]
    x, y = grid.centres(0, 0)
    places = np.stack([_rounded((np.asarray(points.x) - x) / grid.dx),
                       _rounded((y - np.asarray(points.y)) / grid.dy)],
                      axis=1)
    cells = np.stack([cols, rows], axis=1).astype("float64")
    # what a cell takes, from the sums and from their products with the height
    parts = np.stack([total, total * base])
    if forcing.interpolation == "nearest":
        nearest, _ = needed_cells(cells, places,
                                  np.ones(len(places), dtype=bool))
        fell, raised = parts[:, nearest]
    else:
        fell, raised = np.empty((2, len(cells)))
        step = max(1, BLOCK // len(places))
        for first in range(0, len(cells), step):
            here = np.s_[first:first + step]
            fell[here], raised[here] = parts @ _weights(places, cells[here])
    return float(np.mean(fell * (1 + rate * height) - rate * raised))


def _rounded(values):
    """Whole numbers as DHSVM's Round makes them: a half goes away from
    0."""
    return np.copysign(np.floor(np.abs(values) + 0.5), values)


def _weights(places, cells):
    """The share of every station in every cell, as (station, cell)."""
    square = (places[:, :1] - cells[:, 0]) ** 2 \
        + (places[:, 1:] - cells[:, 1]) ** 2
    there = square == 0
    square[there] = 1
    weights = 1 / square
    weights = _rounded(BYTE * weights / weights.sum(axis=0))
    alone = there.any(axis=0)
    weights[:, alone] = np.arange(len(places))[:, None] \
        == there[:, alone].argmax(axis=0)
    return weights / weights.sum(axis=0)
