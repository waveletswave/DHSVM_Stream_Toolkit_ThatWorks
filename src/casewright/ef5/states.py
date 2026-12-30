"""The state from which EF5 starts, for a run that goes on from an earlier
one.

EF5 reads four grids at the start of a run from the folder STATES, with the
date of TIME_BEGIN in their names, and writes the same four at TIME_STATE
(CRESTModel.cpp:42-104, KinematicRoute.cpp:129-194 at ac5b513); with snow
there are four more (Snow17Model.cpp:50-110):

crest_SM_20161001_0000.tif  water in the soil, mm
kwr_pCQ_...                 flow to the next cell: m2/s on the ground, m3/s in
                            a channel
kwr_pOQ_...                 flow from the ground into the channel, m2/s
kwr_IR_...                  interflow on its way: mm, divided by the seconds
                            of a step
snow17_wi_...               ice of the snow, mm of water
snow17_wq_...               liquid water in the snow, mm
snow17_deficit_...          what the snow can freeze before it melts, mm
snow17_ati_...              the temperature of the snow, degC, 0 at most

A run that starts from them goes on as if there had been no break. But EF5
starts without a file that is not there, and prints only that it is `not
found!`; so it does in a cell where a grid has no value, and it takes any grid
with as many rows and columns for one of this basin. copy_states() refuses
such files. The last of the first four belongs to a time step: with another
one the run would begin with another amount of interflow.
"""

import re
import shutil
from pathlib import Path

import numpy as np

from casewright.ef5.grids import (NOT_NEGATIVE, Fault, basin_values,
                                  cells_of)
from casewright.ef5.terrain import EF5Error

STATE_FILES = ("crest_SM", "kwr_pCQ", "kwr_pOQ", "kwr_IR")
ICE, WATER = "snow17_wi", "snow17_wq"
SNOW_FILES = (ICE, WATER, "snow17_deficit", "snow17_ati")
COLDEST = -100.0                # degC
SPANS = {"snow17_ati": (COLDEST, 0)}        # the others are 0 or above
STAMP = re.compile(r"\d{8}_\d{4}")
COLD = "where EF5 would start without it"


def state_name(kind, stamp):
    return f"{kind}_{stamp}.tif"


def state_stamp(moment):
    """The date in the names of the files for a time in UTC."""
    return f"{moment:%Y%m%d_%H%M}"


def copy_states(case, source, stamp, folder, moment, most, snow=False):
    """Copy the state with the date ``stamp`` from the folder ``source`` into
    ``folder``, under the date ``moment``; return notes for the user. ``most``
    is the most water that the soil of each cell of the basin takes, mm; with
    ``snow`` the state has that of the snow too."""
    cells, state = cells_of(case), {}

    def read(kind):
        path = Path(source) / state_name(kind, stamp)
        try:
            return path, basin_values(
                path, cells, COLD, span=SPANS.get(kind, NOT_NEGATIVE)
                ).astype("float64")
        except Fault as fault:
            raise EF5Error(f"{path}: {fault}") from None
    for kind in STATE_FILES + SNOW_FILES * snow:
        path, state[kind] = read(kind)
        shutil.copyfile(path,
                        Path(folder) / state_name(kind, state_stamp(moment)))
    notes, water = [], state["crest_SM"]
    over = np.maximum(water - most, 0)
    # a soil that is full holds wm, as 4-byte floats
    wet = over > 1e-5 * water
    if wet.any():
        notes.append(
            f"note: in {int(wet.sum())} of the {wet.size} cells of the basin "
            "the given state has more water in the soil than wm, "
            f"{over.mean():.3g} mm over the basin. It was made with another "
            "wm. EF5 turns that water into interflow in the first step "
            "(CRESTModel.cpp:161-169, 238-255)")
    if snow:
        there = (state[ICE] + state[WATER]).mean()
        notes.append(f"the given state has {there:.3g} mm of water in the "
                     "snow, the mean of the basin")
    elif (Path(source) / state_name(ICE, stamp)).exists():
        there = sum(read(kind)[1] for kind in (ICE, WATER)).mean()
        notes.append(f"note: the given state has {there:.3g} mm of water in "
                     "the snow, the mean of the basin. This run has no snow "
                     "and leaves it out")
    return notes
