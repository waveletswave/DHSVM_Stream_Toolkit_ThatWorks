"""The state from which EF5 starts, for a run that goes on from an earlier
one.

EF5 reads four grids at the start of a run from the folder STATES, with the
date of TIME_BEGIN in their names, and writes the same four at TIME_STATE
(CRESTModel.cpp:42-104, KinematicRoute.cpp:129-194 at ac5b513):

crest_SM_20161001_0000.tif  water in the soil, mm
kwr_pCQ_...                 flow to the next cell: m2/s on the ground, m3/s in
                            a channel
kwr_pOQ_...                 flow from the ground into the channel, m2/s
kwr_IR_...                  interflow on its way: mm, divided by the seconds
                            of a step

A run that starts from them goes on as if there had been no break. But EF5
starts without a file that is not there, and prints only that it is `not
found!`; so it does in a cell where a grid has no value, and it takes any grid
with as many rows and columns for one of this basin. copy_states() refuses
such files. The last of the four belongs to a time step: with another one the
run would begin with another amount of interflow.
"""

import re
import shutil
from pathlib import Path

import numpy as np
import rasterio

from casewright.ef5.grids import cells_of, fault
from casewright.ef5.terrain import EF5Error

STATE_FILES = ("crest_SM", "kwr_pCQ", "kwr_pOQ", "kwr_IR")
STAMP = re.compile(r"\d{8}_\d{4}")
COLD = "where EF5 would start without it"


def state_name(kind, stamp):
    return f"{kind}_{stamp}.tif"


def state_stamp(moment):
    """The date in the names of the files for a time in UTC."""
    return f"{moment:%Y%m%d_%H%M}"


def copy_states(case, source, stamp, folder, moment, most):
    """Copy the state with the date ``stamp`` from the folder ``source`` into
    ``folder``, under the date ``moment``; return notes for the user. ``most``
    is the most water that the soil of each cell of the basin takes, mm."""
    cells = cells_of(case)
    for kind in STATE_FILES:
        path = Path(source) / state_name(kind, stamp)
        found = fault(path, cells, COLD)
        if found:
            raise EF5Error(f"{path}: {found[1]}")
        shutil.copyfile(path,
                        Path(folder) / state_name(kind, state_stamp(moment)))
    with rasterio.open(Path(source) / state_name(STATE_FILES[0],
                                                 stamp)) as src:
        water = src.read(1)[cells.inside].astype("float64")
    over = np.maximum(water - most, 0)
    # a soil that is full holds wm, as 4-byte floats
    wet = over > 1e-5 * water
    if not wet.any():
        return []
    return [f"note: in {int(wet.sum())} of the {wet.size} cells of the basin "
            "the given state has more water in the soil than wm, "
            f"{over.mean():.3g} mm over the basin. It was made with another "
            "wm. EF5 turns that water into interflow in the first step "
            "(CRESTModel.cpp:161-169, 238-255)"]
