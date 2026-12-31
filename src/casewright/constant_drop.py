"""Does the area at which channels begin pass the constant drop test?

The streams of a network have orders (Strahler): 1 from the head of a channel
on, and one more below the place where two of the same order meet. In a network
that fits the land the streams of every order fall about as far in the mean.
Where channels begin too high on the slopes there are many short streams of
order 1, and they fall less than the others. The test holds the mean drop of
order 1 against that of all higher ones, with Student's t and one variance for
both groups. While |t| is below 2, chance alone can explain the difference
(about 95%).

    Tarboton, D.G., Bras, R.L., Rodriguez-Iturbe, I. (1991): On the extraction
    of channel networks from digital elevation data. Hydrological Processes
    5(1), 81-100, doi:10.1002/hyp.3360050107.
    Tarboton, D.G., Ames, D.P. (2001): Advances in the mapping of flow networks
    from digital elevation data. World Water and Environmental Resources
    Congress 2001, doi:10.1061/40569(2001)166.

A stream is the whole way of one order, through every place where a smaller one
joins it, and not one link between two confluences. Its drop is the elevation
of its first cell less that of the cell in which it runs into another stream.
The one that leaves the basin is cut there, so its drop is not known, and it is
left out. TauDEM, the program of the first author, does the same: its numbers
are those of this module (docs/audit/constant_drop_2026_12_31.md).

A pass is no proof. A small basin has few streams, and then only a large
difference shows. Nor does the test name an upper end.

The papers, and TauDEM, take the smallest area that passes. What is suggested
here is another one where that one is a chance hit among areas that fail: see
divide.
"""

import math
from dataclasses import dataclass

import numpy as np

from casewright.standard_case import ESRI_STEPS

LIMIT = 2.0             # of |t|: from it on the two means differ
LEAST = 5               # streams in each of the two groups. This is a choice
#                         of this package: TauDEM gives a t from two on
CELLS = 5               # the smallest area that is tried, as in TauDEM
STEPS = 1, 1.5, 2, 3, 5, 7      # areas in each power of ten
VAGUE = 0.5             # of the mean drop of order 1. If chance explains a
#                         larger difference, a pass says little


@dataclass(frozen=True)
class DropTest:
    """The test for the channels that begin at one area."""

    area: float                 # m2
    first: np.ndarray           # m, the drop of each stream of order 1
    higher: np.ndarray          # m, and of each of a higher order

    @property
    def streams(self):
        """How many there are in each group."""
        return len(self.first), len(self.higher)

    @property
    def enough(self):
        """Whether both groups have LEAST streams."""
        return min(self.streams) >= LEAST

    @property
    def means(self):
        """The mean drop of each group, m; NaN for one without streams."""
        return tuple(float(np.mean(drops)) if len(drops) else math.nan
                     for drops in (self.first, self.higher))

    @property
    def chance(self):
        """Up to which difference of the two means chance explains it, m; NaN
        where the streams are too few to say."""
        n, m = self.streams
        if min(n, m) < 1 or n + m < 3:
            return math.nan
        squares = sum(float(np.sum((drops - np.mean(drops)) ** 2))
                      for drops in (self.first, self.higher))
        return LIMIT * math.sqrt(squares / (n + m - 2) * (1 / n + 1 / m))

    @property
    def t(self):
        """Below 0 where the streams of order 1 fall less."""
        first, higher = self.means
        if self.chance == 0:            # each stream of a group falls alike
            return math.copysign(math.inf, first - higher) \
                if first != higher else 0.0
        return LIMIT * (first - higher) / self.chance

    @property
    def passes(self):
        return abs(self.t) < LIMIT

    @property
    def vague(self):
        """Whether even a large difference can be one of chance: where there
        are few streams, or where some drop much further than others."""
        return self.chance > VAGUE * self.means[0]


@dataclass(frozen=True)
class Drops:
    """What the test finds in a case."""

    own: DropTest               # of the channels of the case
    others: tuple = ()          # DropTest, of other areas, the smallest first
    begins: int = 0             # the place in them from which on they pass
    known: bool = True          # whether the case tells where the channels
    #                             begin with another area

    @property
    def least(self):
        """The least area that is suggested, m2; None where the smallest one
        passes already, or where none does better than those below it."""
        return self.others[self.begins].area \
            if 0 < self.begins < len(self.others) else None

    @property
    def odd(self):
        """The areas that pass below that place, and those that fail from it
        on."""
        return ([test for test in self.others[:self.begins] if test.passes],
                [test for test in self.others[self.begins:]
                 if not test.passes])

    @property
    def every(self):
        """The test for each area, that of the case in its place."""
        return sorted([self.own, *(test for test in self.others
                                   if test.area != self.own.area)],
                      key=lambda test: test.area)

    @property
    def smallest(self):
        """The smallest of these areas that passes, m2, which the papers and
        TauDEM take; None where none does."""
        return next((test.area for test in self.every
                     if test.enough and test.passes), None)

    @property
    def largest(self):
        """The largest of them that leaves enough streams, m2; None where none
        does."""
        return max((test.area for test in self.every if test.enough),
                   default=None)

    @property
    def at_odds(self):
        """Whether the area of the case passes though it is smaller than what
        is suggested, or fails though it is not."""
        if not (self.own.enough and self.others):
            return False
        smaller = self.own.area < self.others[self.begins].area \
            if self.begins < len(self.others) \
            else self.own.area <= self.others[-1].area
        return self.own.passes == smaller


def of_case(case):
    """The test for the channels of a standard case, and for other areas.

    With another area a channel is there where at least that much drains along
    the flow directions. That is how pyflwdir draws the channels of the case
    too. GRASS counts otherwise, by an accumulation that the case does not
    keep. So where the channels are not those of the drainage area, nothing is
    said of other areas.
    """
    fields = case.fields
    area = float(case.parameters["routing.channel_area_m2"].value)
    inside = fields["basin_mask"].values == 1
    to = downstream(fields["flow_direction"].values, inside)
    drains = np.where(inside, fields["drainage_area"].values, 0.0).ravel()
    # the surface that the directions follow, where the case has one
    surface = fields.get("elevation_routing", fields["elevation"])
    height = surface.values.astype("float64").ravel()
    channels = np.zeros(inside.shape, dtype=bool)
    cells = case.network.channel_cells
    channels[cells.row, cells.col] = True
    channels = channels.ravel()
    own = drop_test(to, drains, height, channels, area)
    if not np.array_equal(channels, drains >= area):
        return Drops(own, known=False)
    others = tuple(of_areas(to, drains, height, case.grid.dx * case.grid.dy))
    return Drops(own, others, divide([test.passes for test in others]))


def of_areas(to, drains, height, cell):
    """The test for one round area after the other, from CELLS cells of
    ``cell`` m2 up to where one of the two groups has too few streams. The
    others are as for streams, with the ``height`` of each cell."""
    for area in areas(CELLS * cell, drains.max()):
        found = drop_test(to, drains, height, drains >= area, area)
        if not found.enough:
            return
        yield found


def areas(least, most):
    """Round areas from ``least`` to ``most``."""
    power = math.floor(math.log10(least))
    while 10.0 ** power <= most:
        for step in STEPS:
            if least <= step * 10.0 ** power <= most:
                yield step * 10.0 ** power
        power += 1


def divide(passes):
    """The place that parts best those that fail, before it, from those that
    pass: with the fewest on the wrong side, and of equally good ones the
    last. It is behind the last one if no other does better.

    This rule is one of this package. The first area that passes, which the
    papers take, can be far below others that fail: then it gives many more
    channels, by chance."""
    wrong = [sum(passes[:place]) + sum(not good for good in passes[place:])
             for place in range(len(passes) + 1)]
    return len(passes) - wrong[::-1].index(min(wrong))


def drop_test(to, drains, height, channels, area):
    """The test for the cells ``channels``; for the others see streams."""
    ended = [(order, height[first] - height[end])
             for order, first, end in streams(to, drains, channels)
             if end >= 0]
    return DropTest(area,
                    np.array([drop for order, drop in ended if order == 1]),
                    np.array([drop for order, drop in ended if order > 1]))


def downstream(direction, inside):
    """For each cell, by its place in the flattened grid, the one that it
    drains to; -1 where that is not in the basin."""
    rows, cols = direction.shape
    to = np.full(direction.size, -1)
    for code, (down, right) in ESRI_STEPS.items():
        row, col = np.nonzero(inside & (direction == code))
        here, row, col = row * cols + col, row + down, col + right
        there = (0 <= row) & (row < rows) & (0 <= col) & (col < cols)
        here, row, col = here[there], row[there], col[there]
        there = inside[row, col]
        to[here[there]] = row[there] * cols + col[there]
    return to


def streams(to, drains, channels):
    """The Strahler streams of a network, each as (order, first cell, the cell
    of the other stream that it runs into, or -1 where it leaves the network).

    ``to`` is that of downstream, ``drains`` the area that drains through each
    cell, and ``channels`` says which cells are channels.
    """
    cells = np.flatnonzero(channels)
    # what lies upstream of a cell drains less, so it comes before it
    cells = cells[np.argsort(drains[cells], kind="stable")]
    coming, found = {}, []      # {a cell: the streams that run into it}
    for cell, end in zip(cells.tolist(), to[cells].tolist()):
        above = coming.pop(cell, ())
        if not above:
            order, first = 1, cell
        elif len(above) == 1:
            (order, first), = above
        else:
            order = max(order for order, _ in above)
            highest = [first for other, first in above if other == order]
            goes_on = len(highest) == 1
            found += [(other, first, cell) for other, first in above
                      if not (goes_on and other == order)]
            order, first = (order, highest[0]) if goes_on else (order + 1,
                                                                cell)
        if end >= 0 and channels[end]:
            coming.setdefault(end, []).append((order, first))
        else:
            found.append((order, first, -1))
    return found
