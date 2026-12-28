"""The state from which DHSVM starts: a cold start, or the state files of an
earlier run.

DHSVM reads four files at the start of a run (InitModelState.c:77-398,
ChannelState.c:64-91, at e6f333d). Their names hold the date of `Model
Start`, as MM.DD.YYYY.HH.MM.SS:

Interception.State.<date>.bin   rain on each canopy layer, snow on each
                                canopy layer, m of water; and one store for
                                snow that has melted there and not dripped
Snow.State.<date>.bin           the eight maps of SNOW
Soil.State.<date>.bin           moisture of each soil layer and of the soil
                                below them, m3/m3; temperature of the
                                surface and of each layer, degC; stored
                                heat, W/m2; water on the surface, m
Channel.State.<date>            text: a line for each reach, with its ID and
                                the water in it, m3

The first three hold maps of 4-byte floats, one after the other, rows from
north to south. DHSVM writes files of the same form at a `State Date`, with
-9999 outside the basin, and inside it for a canopy layer that the class of
a cell does not have (StoreModelState.c:189-196, 211-218).

What DHSVM does with them (source):

- The number of canopy layers and of soil layers is the largest of any class
  (InitTables.c:164-165, 374-375). It finds a map by its place in the file:
  one that is too short stops it (FileIOBin.c:90-94), and one with more
  layers is misread without a word.
- Rain and snow on the canopy and the moisture of the soil count as 0 where
  they are below 0, and a soil layer that is drier than the wilting point is
  set to it (InitModelState.c:103, 129, 321-336). So the state of another
  basin, with -9999 in cells of this one, would start there with a dry soil.
  copy_states() refuses it. The soil below the layers is not raised to field
  capacity: the source means to (328-331), but compares with a number that is
  never set and stays 0 (InitTerrainMaps.c:332-333, 396-397).
- It counts the canopy layers of a cell from the top and drops the water on
  those that its class does not have (InitModelState.c:97-99, 123-125). So
  after a change of the vegetation, as by a fire, a layer can lose its water
  or begin without any. copy_states() says in how many cells.
- The depth of the water table follows from the moisture of the soil below
  the layers, with the porosity and the field capacity of the last layer
  (WaterTableDepth.c:76-77, 128-137). At field capacity it lies at the
  bottom of the soil, and nothing runs from the cell to the next one
  (RouteSubSurface.c:197-221). A cell with less has to fill up first, and
  that water comes off the flow (docs/audit/soil_state_2026_12_28.md).
  copy_states() says in how many cells and how much. More water than the
  pores hold rises, and what comes out at the surface is lost with a warning
  in the output of DHSVM (InitModelState.c:409-426).
- Two things are not in the files, so a run that starts from them is not the
  one that goes on. The flow of water in the soil between cells starts at 0
  (InitModelState.c:407): in the first step nothing runs downhill. And for
  the longwave radiation under it a canopy has, in the first step, a
  temperature of 0 degC (InitTerrainMaps.c:583, 591; RadiationBalance.c:56,
  217-241): under one that is warmer less snow melts, and more of the water
  on it evaporates. After a break in the wettest hour of a month the flow of
  the next two weeks was 5% lower, after one at the end of a dry time 0.2%
  (docs/audit/input_set_2026_12_27.md).
- The temperatures and the stored heat of the soil count only with `Sensible
  Heat Flux = TRUE` (soil.py). A cold start has 0 there.
- A reach that is missing in Channel.State stops DHSVM with status 55
  (ChannelState.c:86-87). It passes over one that it does not know.
"""

import re
from pathlib import Path

import numpy as np

from casewright.dhsvm import DhsvmFileError
from casewright.dhsvm.settings import canopy_layers

INTERCEPTION, SNOW_PACK, SOIL, CHANNEL = (
    "Interception.State", "Snow.State", "Soil.State", "Channel.State")
# The maps of Snow.State, each once: is there snow, steps since the last
# snowfall, water in all of it (m), liquid water in the lower layer (m) and
# temperature of it (degC), the same two of the upper layer, and the cold
# content (J/m2).
SNOW = ("HasSnow", "LastSnow", "Swq", "PackWater", "TPack", "SurfWater",
        "TSurf", "ColdContent")
STAMP = re.compile(r"\d\d\.\d\d\.\d{4}\.\d\d\.\d\d\.\d\d")
OUTSIDE = -9999                 # what DHSVM writes outside the basin
CHANNEL_WATER = 0.05            # m, depth of it at a cold start; a choice
LISTED = 5                      # names in a message
ROUNDING = 1e-6                 # m3/m3, of 4-byte numbers and of six digits


class StateFileError(DhsvmFileError):
    """DHSVM cannot start from these state files."""


def state_stamp(moment):
    """The date in the names of the state files."""
    return f"{moment:%m.%d.%Y.%H.%M.%S}"


def write_cold_start(case, folder, moment):
    """Write the state of a cold start at ``moment``, on the clock of DHSVM,
    into ``folder``: every soil at field capacity, neither snow nor water on
    the canopy, and CHANNEL_WATER in the channels."""
    folder, stamp = Path(folder), state_stamp(moment)
    canopies, layers = _layers(case)
    capacity = np.array([item.values["field_capacity"]
                         for item in case.soil.classes], "<f4")
    # the soil below the layers has the values of the last one
    capacity = np.hstack([capacity, capacity[:, -1:]])
    soil = _empty(case, 2 * layers + 4)
    soil[:layers + 1] = np.moveaxis(
        capacity[case.fields["soil_class"].values.astype(int) - 1], -1, 0)
    for kind, maps in ((INTERCEPTION, _empty(case, 2 * canopies + 1)),
                       (SNOW_PACK, _empty(case, len(SNOW))), (SOIL, soil)):
        maps.tofile(folder / _name(kind, stamp))
    reaches = case.network.reaches
    volumes = CHANNEL_WATER * reaches.width * reaches.length
    (folder / _name(CHANNEL, stamp)).write_text("".join(
        f"{reach} {volume:.6f}\n"
        for reach, volume in zip(reaches.reach_id, volumes)))


def copy_states(case, source, stamp, folder, moment):
    """Copy the state files with the date ``stamp`` from the folder
    ``source`` into ``folder``, under the date ``moment``; return notes for
    the user. Files that DHSVM would misread for ``case`` are refused."""
    source, folder = Path(source), Path(folder)
    canopies, layers = _layers(case)
    contents, notes = {}, []
    for kind, count, said in (
            (INTERCEPTION, 2 * canopies + 1,
             f"2 x {canopies} canopy layers + 1 = "),
            (SNOW_PACK, len(SNOW), ""),
            (SOIL, 2 * layers + 4, f"2 x {layers} soil layers + 4 = ")):
        path = _existing(source, kind, stamp)
        contents[kind] = path.read_bytes()
        values = _basin_values(path, contents[kind], case, count, said)
        if kind == INTERCEPTION:
            # a cell can be without a canopy layer, but not without the rest
            notes += _canopy_notes(case, values[:-1])
            values = values[-1:]
        outside = int((values == OUTSIDE).any(axis=0).sum())
        if outside:
            raise StateFileError(
                f"{path}: {outside} cells of the basin have {OUTSIDE}, which "
                "DHSVM writes outside the basin of a run. The states are "
                "those of another basin")
        if kind == SOIL:
            notes += _wet_notes(case, values[:layers + 1])
            notes += _dry_notes(case, values[:layers + 1])
    path = _existing(source, CHANNEL, stamp)
    contents[CHANNEL] = path.read_bytes()
    _check_reaches(path, contents[CHANNEL], case.network.reaches.reach_id)
    for kind, content in contents.items():
        (folder / _name(kind, state_stamp(moment))).write_bytes(content)
    return notes


def _layers(case):
    """How many canopy layers and soil layers the state has."""
    return canopy_layers(case.vegetation.classes), len(case.soil.layers)


def _empty(case, count):
    return np.zeros((count, *case.grid.shape), "<f4")


def _name(kind, stamp):
    return f"{kind}.{stamp}" + ("" if kind == CHANNEL else ".bin")


def _existing(source, kind, stamp):
    """The path of a state file; stops where it is not there, and says for
    which dates the folder has one."""
    path = source / _name(kind, stamp)
    if path.is_file():
        return path
    dates = sorted({found.group() for item in source.glob(f"{kind}.*")
                    if (found := STAMP.search(item.name))},
                   key=lambda date: (date[6:10], date))
    more = f" and {len(dates) - LISTED} more" * (len(dates) > LISTED)
    raise StateFileError(f"{path} is not there. The folder has {kind} for "
                         + (", ".join(dates[:LISTED]) + more or "no date"))


def _basin_values(path, content, case, count, said):
    """What a state file has in the cells of the basin, as map x cell; stops
    unless it holds ``count`` maps with a number in each of these cells."""
    rows, cols = case.grid.shape
    need = 4 * count * rows * cols
    if len(content) != need:
        raise StateFileError(
            f"{path} has {len(content)} bytes. For this case DHSVM reads "
            f"{said}{count} maps of {rows} x {cols} numbers of 4 bytes from "
            f"it, which are {need}")
    values = np.frombuffer(content, "<f4").reshape(count, rows, cols)[
        :, _basin(case)]
    wrong = int((~np.isfinite(values)).sum())
    if wrong:
        raise StateFileError(f"{path}: {wrong} value{'s' * (wrong > 1)} in "
                             "the basin that are no number")
    return values


def _basin(case):
    return case.fields["basin_mask"].values == 1


def _of_the_class(case, name, table):
    """The row of ``table``, one for each class, of every cell of the basin;
    ``name`` is the map of the classes."""
    return np.asarray(table)[
        case.fields[name].values[_basin(case)].astype(int) - 1]


def _canopy_notes(case, water):
    """Notes where the given state has rain and snow (``water``, layer x
    cell, first all of the rain) on other canopy layers than the classes of
    this case: then it was made with other vegetation."""
    layers = _of_the_class(case, "vegetation_class", [
        len(item.canopy) for item in case.vegetation.classes])
    there = np.arange(len(water) // 2)[:, None] < layers
    there = np.vstack([there, there])
    cells = f"of the {layers.size} cells of the basin the given state has"
    notes = []
    dry = int((there & (water == OUTSIDE)).any(axis=0).sum())
    if dry:
        notes.append(
            f"note: in {dry} {cells} no water for a canopy layer that the "
            "class of the cell has. It was made with other vegetation. DHSVM "
            "starts with nothing on that layer (InitModelState.c:103, 129)")
    lost = np.where(there, 0, water.clip(0))
    if lost.any():
        notes.append(
            f"note: in {int(lost.any(axis=0).sum())} {cells} water on a "
            "canopy layer that the class of the cell does not have, "
            f"{1000 * lost.sum() / layers.size:.3g} mm over the basin. It "
            "was made with other vegetation. DHSVM drops that water "
            "(InitModelState.c:97-99, 123-125)")
    return notes


def _wet_notes(case, moisture):
    """A note where the soil holds more water than its pores can: then the
    states were made with another soil."""
    porosity = np.array([item.values["porosity"]
                         for item in case.soil.classes], "float32")
    porosity = np.hstack([porosity, porosity[:, -1:]])
    limit = _of_the_class(case, "soil_class", porosity).T
    wet = int((moisture > limit + ROUNDING).any(axis=0).sum())
    if not wet:
        return []
    return [f"note: in {wet} of the {moisture.shape[1]} cells of the basin "
            "the given state has more water in a soil layer than its pores "
            "hold. It was made with another soil. DHSVM lets that water rise "
            "and drops what comes out at the surface "
            "(InitModelState.c:409-426)"]


def _dry_notes(case, moisture):
    """Notes where the soil holds less than no water, and where it holds less
    than its field capacity below the layers."""
    cells = (f"of the {moisture.shape[1]} cells of the basin the given state "
             "has")
    notes = []
    none = int((moisture < 0).any(axis=0).sum())
    if none:
        notes.append(
            f"note: in {none} {cells} less than no water in the soil, down to "
            f"{moisture.min():.4g} m3/m3. DHSVM sets it to 0, and in a soil "
            "layer to the wilting point (InitModelState.c:321-336)")
    capacity = _of_the_class(case, "soil_class", np.array([
        item.values["field_capacity"][-1] for item in case.soil.classes]))
    held = moisture[-1].clip(0).astype("float64")
    dry = held < capacity - ROUNDING
    if dry.any():
        thick = (case.fields["soil_depth"].values[_basin(case)]
                 - sum(case.soil.layers))
        lack = 1000 * ((capacity - held) * thick)[dry].sum() / dry.size
        notes.append(
            f"note: in {int(dry.sum())} {cells} less water than field "
            f"capacity in the soil below the layers, {lack:.3g} mm over the "
            "basin. DHSVM does not make up for it (InitModelState.c:328-"
            "331). It comes off the flow, because nothing runs from such a "
            "cell to the next one until it has filled up (WaterTableDepth.c:"
            "128-133, RouteSubSurface.c:197-221)")
    return notes


def _check_reaches(path, content, reaches):
    """Stop unless a Channel.State has the water of each reach, once."""
    known, found = {int(reach) for reach in reaches}, set()
    lines = content.decode("ascii", errors="replace").splitlines()
    for number, line in enumerate(lines, start=1):
        try:
            reach, volume = line.split()
            reach, volume = int(reach), float(volume)
            if not 0 <= volume < float("inf"):
                raise ValueError
        except ValueError:
            raise StateFileError(f"{path}, line {number}: must hold the ID "
                                 "of a reach and the water in it, m3; got "
                                 f"{line!r}") from None
        if reach in found:
            raise StateFileError(f"{path}: reach {reach} is there twice")
        if reach not in known:
            raise StateFileError(f"{path} has reach {reach}, which the "
                                 "network does not have. The states are "
                                 "those of another network")
        found.add(reach)
    missing = sorted(known - found)
    if missing:
        raise StateFileError(
            f"{path} has no storage for reach {missing[0]}"
            + f" and {len(missing) - 1} more" * (len(missing) > 1)
            + ". The states are those of another network")
