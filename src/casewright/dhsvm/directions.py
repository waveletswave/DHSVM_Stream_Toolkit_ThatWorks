"""DHSVM's own flow directions, followed without running the model.

DHSVM reads no flow directions. It finds them in the DEM, for the water on
the ground and, with Gradient = TOPOGRAPHY, for the water in the soil
(source: RouteSubSurface.c:176-181). Water leaves the cells only where one
has a channel (source: DHSVMChannel.c:240-251). So a channel network has to
lie where these directions lead, whatever directions it was made from. On a
flat or in a pit of the DEM they lead round in a loop, and the water of
every cell behind it stays on the ground: DHSVM gives no message and ends
with status 0 (run: docs/audit/chiwawa_flows_2026_12_26.md).

`casewright build` therefore follows them on the DEM of a case that is for
DHSVM and stops where they lead to no channel cell (check_stranded_water).
The DEM is not changed: DHSVM gets the original one, and the user repairs
it.

`dhsvm_targets` follows DHSVM/sourcecode/SlopeAspect.c of pnnl/DHSVM-PNNL at
e6f333d (BSD 2-clause, see PROVENANCE.md), for eight routing neighbours. With
four, DHSVM's default (source: InitConstants.c:102), a cell splits its water
between at most two neighbours (source: SlopeAspect.c:135-177). That was not
looked at (open), so the input written for DHSVM has to set Routing
Neighbors = 8.
"""

import numpy as np

from casewright.standard_case import Parameter

# The eight routing neighbours in DHSVM's order, as steps in row and column
# (source: globals.c:16-17)
NEIGHBOURS = ((1, -1), (1, 0), (1, 1), (0, 1), (-1, 1), (-1, 0), (-1, -1),
              (0, -1))
LISTED = 10     # places that a message names


class StrandedWaterError(Exception):
    """DHSVM would leave water on the ground, and nothing allows it."""


def dhsvm_targets(dem, mask, cell):
    """The cell that takes each cell's water in DHSVM, as a position in the
    flattened grid; a cell outside the mask points at itself. ``cell`` is
    the grid spacing in m.

    A cell gives all it has to the neighbour inside the mask with the
    largest drop per distance, the first of equals in the order of
    NEIGHBOURS. A rise of less than 0.001 counts as a drop of zero, so on a
    flat, and in a pit that is shallow enough, that neighbour is not lower
    (source: SlopeAspect.c:178-227). A deeper pit gives to its lowest
    neighbour (source: SlopeAspect.c:282-308). Elevations are the 4-byte
    numbers that DHSVM reads.

    A neighbour at exactly 0 m is passed over, except by a pit. DHSVM gives
    the neighbours outside the mask the value that the mask has there, and
    knows them by that elevation (source: SlopeAspect.c:187, 264). The value
    is 0, which the input written for DHSVM has to keep: Outside Basin
    Value = 0.
    """
    rows, cols = dem.shape
    height = dem.astype("float32")
    missing = int(np.isnan(height[mask]).sum())
    if missing:
        raise ValueError(f"the DEM has no elevation in {missing} cells of "
                         "the mask")
    around, inside = np.pad(height, 1), np.pad(mask, 1)
    best = np.full(dem.shape, -1)
    best_drop = np.full(dem.shape, -9999.0)
    lowest = np.full(dem.shape, -1)
    lowest_height = np.full(dem.shape, np.inf)
    side = np.float32(cell)
    for n, (dr, dc) in enumerate(NEIGHBOURS):
        part = np.s_[1 + dr:1 + dr + rows, 1 + dc:1 + dc + cols]
        fall = height - around[part]            # single precision, as in C
        if dr and dc:
            drop = fall.astype("float64") / np.sqrt(np.float64(2 * side**2))
        else:
            drop = fall / side
        drop = drop.astype("float32").astype("float64")
        drop[(drop < 0) & (drop > -0.001)] = 0
        seen = inside[part] & (around[part] != 0)
        better = seen & (drop >= 0) & (drop > best_drop)
        best[better], best_drop[better] = n, drop[better]
        lower = inside[part] & (around[part] < lowest_height)
        lowest[lower], lowest_height[lower] = n, around[part][lower]
    best = np.where(best < 0, lowest, best)
    step = np.array(NEIGHBOURS)[np.maximum(best, 0)]
    row, col = np.indices(dem.shape)
    target = (row + step[..., 0]) * cols + col + step[..., 1]
    return np.where(mask & (best >= 0), target, row * cols + col).ravel()


def stranded(targets, channels, mask):
    """Follow the directions from every cell of the mask to the place where
    its water ends. Returns two maps: the number of that place, which is 0
    where the water reaches a channel cell, and the cells that pass the
    water round.

    A cell without a channel hands its surface water to its target, one
    cell in a time step (source: RouteSurface.c:61-114). Where the
    directions lead to no channel cell they end in a loop, in which the
    water goes round and stays. Each loop is a place. The places are
    numbered from 1, the one with the most cells behind it first; of equal
    ones, the one that comes first in the grid.
    """
    takes = (channels & mask).ravel()
    step = targets.copy()
    step[takes] = np.flatnonzero(takes)
    end = step
    for _ in range(step.size.bit_length()):     # more steps than cells
        end = end[end]
    lost = mask.ravel() & ~takes[end]
    loop = np.zeros(step.size, bool)
    loop[end[lost]] = True      # every cell of a loop ends its own path
    number = np.zeros(step.size, dtype=int)
    count = 0
    for cell in np.flatnonzero(loop).tolist():
        if not number[cell]:
            count += 1
        while not number[cell]:
            number[cell] = count
            cell = int(step[cell])
    place = np.where(lost, number[end], 0)
    behind = np.bincount(place, minlength=count + 1)[1:]
    rank = np.zeros(count + 1, dtype=int)
    rank[1 + np.argsort(-behind, kind="stable")] = np.arange(1, count + 1)
    return rank[place].reshape(mask.shape), loop.reshape(mask.shape)


def describe(place, loop, mask, grid):
    """What ``stranded`` found, as lines for the user: how many cells there
    are and what share of the basin, and one line for each place, at most
    LISTED of them, with the centre of one of its cells in the coordinate
    system of ``grid``."""
    lost, total = int((place > 0).sum()), int(mask.sum())
    places = int(place.max())
    share = lost / total
    share = "less than 0.01%" if share < 0.00005 else f"{share:.2%}"
    lines = [f"from {lost} of the {total} basin cells ({share}) DHSVM's own "
             "flow directions, which it takes from the DEM, lead to no "
             "channel cell; their water would stay on the ground, in "
             f"{places} place{'s' * (places > 1)}"]
    if places > LISTED:
        lines[0] += f", of which the {LISTED} with the most cells follow"
    behind = np.bincount(place.ravel())
    for number in range(1, min(places, LISTED) + 1):
        here = loop & (place == number)
        row, col = np.argwhere(here)[0]
        x, y = grid.centres(row, col)
        cells = int(behind[number])
        lines.append(f"x {x:.1f} y {y:.1f}: {cells} cell{'s' * (cells > 1)}"
                     f"; the water goes round in {int(here.sum())} of them")
    return lines


def check_stranded_water(case, on_stranded_water="stop"):
    """Follow DHSVM's directions on the elevations of ``case``, which DHSVM
    gets as they are; return notes for the user.

    Where they lead from a cell of the basin to no channel cell, this stops
    with StrandedWaterError, unless ``on_stranded_water`` is "report": then
    what was found is among the notes. The choice is kept in the parameters
    of the case.
    """
    if case.network is None:
        raise StrandedWaterError("the case has no channel network that "
                                 "DHSVM's flow directions could lead to")
    mask = case.fields["basin_mask"].values == 1
    cells = case.network.channel_cells
    channels = np.zeros(mask.shape, bool)
    channels[cells.row, cells.col] = True
    place, loop = stranded(
        dhsvm_targets(case.fields["elevation"].values, mask, case.grid.dx),
        channels, mask)
    case.parameters["routing.on_stranded_water"] = Parameter(
        on_stranded_water, "", "configuration")
    if not place.any():
        return ["dhsvm: its own flow directions lead from every basin cell "
                "to a channel cell"]
    lines = describe(place, loop, mask, case.grid)
    if on_stranded_water != "report":
        raise StrandedWaterError("\n".join(
            ["DHSVM would leave water on the ground:"]
            + [f"  - {line}" for line in lines]
            + ["repair the DEM at these places, so that the water finds a "
               "way down to a channel, or set routing.on_stranded_water to "
               "report to go on anyway"]))
    return [f"stranded water, allowed: {lines[0]}"] + [f"  {line}"
                                                       for line in lines[1:]]
