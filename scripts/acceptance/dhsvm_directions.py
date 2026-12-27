"""DHSVM's own flow directions, followed without running the model.

DHSVM reads no flow directions. It finds them in the DEM, for the water on
the ground and, with Gradient = TOPOGRAPHY, for the water in the soil
(source: RouteSubSurface.c:176-181). Water leaves the cells only where one
has a channel (source: DHSVMChannel.c:240-251). So a channel network has to
lie where these directions lead, whatever directions it was made from. The
acceptance scripts of T09 and T11 use this module to count the cells from
which they lead to no channel cell.

`dhsvm_targets` follows DHSVM/sourcecode/SlopeAspect.c of pnnl/DHSVM-PNNL at
e6f333d (BSD 2-clause, see PROVENANCE.md), for eight routing neighbours.
"""

import numpy as np

# The eight routing neighbours in DHSVM's order, as steps in row and column
# (source: globals.c:16-17)
NEIGHBOURS = ((1, -1), (1, 0), (1, 1), (0, 1), (-1, 1), (-1, 0), (-1, -1),
              (0, -1))


def dhsvm_targets(dem, mask, cell):
    """The cell that takes each cell's water in DHSVM, as a position in the
    flattened grid; a cell outside the mask points at itself. ``cell`` is
    the grid spacing in m.

    A cell gives all it has to the neighbour inside the mask with the
    largest drop per distance, the first of equals in the order of
    NEIGHBOURS. A rise of less than 0.001 counts as a drop of zero, so on a
    flat, and in a pit that is shallow enough, that neighbour is not lower
    (source: SlopeAspect.c:178-227). A deeper pit gives to its lowest
    neighbour (source: SlopeAspect.c:282-308).
    """
    rows, cols = dem.shape
    height = dem.astype("float32")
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
        better = inside[part] & (drop >= 0) & (drop > best_drop)
        best[better], best_drop[better] = n, drop[better]
        lower = inside[part] & (around[part] < lowest_height)
        lowest[lower], lowest_height[lower] = n, around[part][lower]
    best = np.where(best < 0, lowest, best)
    step = np.array(NEIGHBOURS)[np.maximum(best, 0)]
    row, col = np.indices(dem.shape)
    target = (row + step[..., 0]) * cols + col + step[..., 1]
    return np.where(mask & (best >= 0), target, row * cols + col).ravel()


def stranded(targets, channels, mask):
    """Follow the directions from every cell of the mask. Returns the cells
    from which they lead to no channel cell, the cells of the loops in which
    those paths end, and the number of loops.

    A cell without a channel hands its surface water to its target, one
    cell in a time step (source: RouteSurface.c:61-114), so in a loop the
    water goes round and stays.
    """
    takes = (channels & mask).ravel()
    step = targets.copy()
    step[takes] = np.flatnonzero(takes)
    end = step
    for _ in range(step.size.bit_length()):     # more steps than cells
        end = end[end]
    lost = mask.ravel() & ~takes[end]
    cells = np.unique(end[lost])
    loops, seen = 0, set()
    for cell in cells.tolist():
        loops += cell not in seen
        while cell not in seen:
            seen.add(cell)
            cell = int(step[cell])
    return lost.reshape(mask.shape), cells, loops
