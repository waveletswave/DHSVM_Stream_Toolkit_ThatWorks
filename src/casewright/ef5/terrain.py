"""EF5's terrain files from a standard case.

dem.asc  elevation, m
ddm.asc  flow direction, ESRI codes: the control file needs ESRIDDM=true
fam.asc  drainage area in cells

All three are ArcInfo ASCII grids with no data outside the basin. The control
file must say PROJ=LAEA: EF5 then takes lengths and areas from the cell size
alone, which suits any projection in metres, and the outlet is given by
column and row (CELLX, CELLY) because EF5 cannot place a longitude and
latitude on such a grid.
"""

from pathlib import Path

import numpy as np

from casewright.standard_case import ESRI_STEPS

NODATA = -9999


class EF5Error(Exception):
    """An EF5 case that cannot be written, or a run that went wrong."""


def write_terrain(case, folder):
    """Write the three grids into ``folder``; return the outlet's (row, col).

    The basin must have one outlet, and all of its cells must drain to it.
    """
    folder = Path(folder)
    grid = case.grid
    if not np.isclose(grid.dx, grid.dy, rtol=1e-9):
        raise EF5Error("EF5 needs square cells; these are "
                       f"{grid.dx:g} x {grid.dy:g} m")
    if case.network is None or len(case.network.outlets) != 1:
        count = 0 if case.network is None else len(case.network.outlets)
        raise EF5Error(f"EF5 needs a basin with one outlet; this has {count}")
    mask = case.fields["basin_mask"].values == 1
    outlet = tuple(int(v) for v in
                   case.network.outlets.loc[0, ["row", "col"]])
    codes = case.fields["flow_direction"].values.astype("int32")
    codes[~mask] = NODATA
    codes[outlet] = _way_out(codes, mask, outlet)
    lost = int(mask.sum()) - count_reaching(codes, mask, outlet, ESRI_STEPS)
    if lost:
        raise EF5Error(f"{lost} basin cells do not drain to the outlet")

    folder.mkdir(parents=True, exist_ok=True)
    cells = case.fields["drainage_area"].values / (grid.dx * grid.dy)
    for name, values, fmt in (
            ("dem", case.fields["elevation"].values, "%.3f"),
            ("ddm", codes, "%d"), ("fam", np.rint(cells), "%d")):
        write_ascii(folder / f"{name}.asc", np.where(mask, values, NODATA),
                    grid, fmt)
    return outlet


def _way_out(codes, mask, outlet):
    """The direction of the outlet cell, which must lead out of the basin:
    EF5 follows no water out of a cell without a direction."""
    def leaves(code):
        row, col = (a + b for a, b in zip(outlet, ESRI_STEPS[code]))
        return not (0 <= row < mask.shape[0] and 0 <= col < mask.shape[1]
                    and mask[row, col])
    own = int(codes[outlet])
    if own in ESRI_STEPS and leaves(own):
        return own
    for code in ESRI_STEPS:
        if leaves(code):
            return code
    raise EF5Error(f"the outlet cell {outlet} lies inside the basin")


def count_reaching(codes, mask, outlet, steps):
    """How many cells of ``mask`` lead to ``outlet`` along ``codes``, whose
    meaning is ``steps``, {code: (row step, column step)}."""
    rows, cols = mask.shape
    size = rows * cols
    target = np.full(size + 1, size)            # the last place: lost
    for code, (dr, dc) in steps.items():
        r, c = np.nonzero(mask & (codes == code))
        to_r, to_c = r + dr, c + dc
        inside = ((to_r >= 0) & (to_r < rows) & (to_c >= 0) & (to_c < cols))
        inside[inside] = mask[to_r[inside], to_c[inside]]
        target[r[inside] * cols + c[inside]] = (to_r * cols + to_c)[inside]
    end = outlet[0] * cols + outlet[1]
    target[end] = end
    # each round doubles the steps taken; a circle never arrives
    for _ in range(int(np.ceil(np.log2(size))) + 1):
        target = target[target]
    return int((target[:-1].reshape(rows, cols)[mask] == end).sum())


def write_ascii(path, values, grid, fmt):
    """Write an ArcInfo ASCII grid."""
    south = grid.north - grid.rows * grid.dy
    with open(path, "w") as f:
        f.write(f"ncols {grid.cols}\nnrows {grid.rows}\n"
                f"xllcorner {grid.west:.6f}\nyllcorner {south:.6f}\n"
                f"cellsize {grid.dx:.10f}\nNODATA_value {NODATA}\n")
        np.savetxt(f, values, fmt=fmt)


def read_ascii(path):
    """Values and header, {name in lower case: text}, of such a grid."""
    with open(path) as f:
        header = dict(f.readline().lower().split() for _ in range(6))
        values = np.loadtxt(f, ndmin=2)
    if values.shape != (int(header["nrows"]), int(header["ncols"])):
        raise EF5Error(f"{path}: {values.shape} values do not match its "
                       "header")
    return values, header
