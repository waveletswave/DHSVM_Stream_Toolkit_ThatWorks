"""How far DHSVM's sums of the water in the basin are off for their rounding.

In each step DHSVM adds up the water in all cells of the basin, and its balance
takes the sum after the last step less the one at the start (MainDHSVM.c:250-
257, FinalMassBalance.c:46-57, at e6f333d). It adds up in numbers of 4 bytes,
one cell after the other (Aggregate.c:58-167), and such a number has seven
digits. With 1.4 m of water in the soil of 20,000 cells the sum comes to
28,000 m, where the next number is 2 mm further, and each layer of each cell
that is added is rounded to that. So both sums are off, and what the one is off
more than the other stands in the balance as water that was lost or made. This
does not grow with the length of a run. It grows with the number of cells and
with the water in them: 1 mm with 20,000 cells, 44 mm with 780,000
(docs/audit/mass_error_2026_12_31.md).

The states at the start and at the end have the water of each cell. Here it is
added up once more, first as DHSVM does it and then in numbers of 8 bytes. The
first sum has to be the one that DHSVM printed. If it is not, the files are not
those of the balance, or DHSVM did what is not done here, and nobody can say
how far its sum is off. One word mends that of the soil in DHSVM (data.h:629).
So a sum with 8 bytes for the soil, or for all, is known here as well.

What DHSVM takes for the water in a cell (source):

- A layer of the soil is as thick as the root zone in the class of vegetation,
  and below the last one lies the rest of the soil. A channel takes a part
  away: its width times its length, down to its cut (AdjustStorage.c:55-80,
  CutBankGeometry.c:75-103). Several channels in a cell are one that is as long
  as all of them, with the mean of their widths and cuts, by their length
  (channel_grid.c:440-490). A cut below the soil ends at 95% of its depth
  (298-300).
- When it reads a state, it takes 0 for a moisture below 0, and in the root
  zones the wilting point of the lowest of them for all that is drier
  (InitModelState.c:321-336). If the soil below them has more water than its
  pores hold, the rest goes up from layer to layer, and what comes out at the
  surface is gone before the balance begins (402-421, WaterTableDepth.c:84-
  107).
- Water on a canopy layer counts where the class of the cell has that layer
  (InitModelState.c:97-107, 123-133; Aggregate.c:85-90).
- What flows from cell to cell in the soil is in the sum (Aggregate.c:160) and
  in no state. It is 0 at the start (InitModelState.c:407), and Mass.Balance
  has it for the end of each step.

DHSVM adds up what falls in the same way. How far that sum is off is known from
the weather of the case (rain.py).
"""

from dataclasses import dataclass
from pathlib import Path

import numpy as np

from casewright.dhsvm.input_set import OUTPUT, STATE
from casewright.dhsvm.states import (INTERCEPTION, SNOW, SNOW_PACK, SOIL,
                                     state_stamp)

FIRST, LAST = "Initial Storage", "Final Storage"    # lines of the balance
STEPS, MOVES = "Mass.Balance", "SatFlow"    # a line for each step, and what
#                                             it calls the water on its way, m
SAME = 0.01                     # mm, the sum of DHSVM and the one made here


@dataclass(frozen=True)
class Rounding:
    """How far two sums of DHSVM are off, the one at the start of a run and
    the one at its end: what DHSVM has less what is in the cells, mm."""

    cells: int | None = None
    start: float | None = None          # None where nobody can say
    end: float | None = None
    most: float | None = None           # that both can be off together
    unknown: str = ""                   # why nobody can say, in words
    mended: bool = False        # whether this DHSVM has more digits for them

    @property
    def change(self):
        """What this puts into the mass error."""
        return self.end - self.start


@dataclass(frozen=True)
class _Ground:
    """The cells of the basin in the order in which DHSVM goes through them,
    along the rows from the north. What there is of each layer of the soil is
    layer x cell."""

    inside: np.ndarray          # of the grid: where they are
    thick: np.ndarray           # m, without what the channels take
    least: np.ndarray           # m3/m3, what DHSVM begins with at least
    pores: np.ndarray           # m3/m3
    canopy: np.ndarray          # how many canopy layers a cell has


class _Unknown(Exception):
    """Why nobody can say it."""


def rounding(folder, entries, balance, begin, end):
    """The Rounding of the run of DHSVM in ``folder``. ``entries`` are the
    lines of its input file, with a key and a value each, ``balance`` those of
    its balance, {name: mm}, and ``begin`` and ``end`` the times of its states,
    on its clock."""
    folder = Path(folder)
    given = {item.key.lower(): item.value for item in entries}
    try:
        ground = _ground(folder, given)
    except OSError as exc:
        return Rounding(unknown=f"{Path(exc.filename).name} cannot be read")
    except (KeyError, ValueError, IndexError):
        return Rounding(unknown="the maps and tables of its input do not go "
                        "together")
    off, why, most, mended = {}, [], 0.0, False
    layers, cells = ground.thick.shape
    for name, place, moment, words in (
            (FIRST, STATE, begin, "start"), (LAST, OUTPUT, end, "end")):
        said = balance.get(name, np.nan)
        # each layer of a cell is rounded once, and its other water once more
        most += (layers + 1) * 500 * float(
            np.spacing(np.float32(said * cells / 1000)))
        try:
            off[words], longer = _off(folder / place, ground,
                                      state_stamp(moment), said, words)
            mended |= longer
        except _Unknown as exc:
            why.append(str(exc))
    return Rounding(cells, off.get("start"), off.get("end"),
                    most if most == most else None, " and ".join(why), mended)


def _off(folder, ground, stamp, said, words):
    """How far the sum of DHSVM at the ``words`` of a run is off, mm, and
    whether it has more digits than that of the published DHSVM. It ``said``
    this sum, and the states of that time are in ``folder``."""
    if said != said:
        raise _Unknown(f"its balance does not have the sum at the {words}")
    try:
        sums = _water(folder, ground, stamp, words == "start")
    except OSError as exc:
        name = Path(exc.filename).name.removesuffix(f".{stamp}.bin")
        raise _Unknown(f"{name} of the {words} is not there") from None
    except (ValueError, IndexError):
        raise _Unknown(f"the states of the {words} have other maps than this "
                       "case") from None
    moves = 0 if words == "start" else _moves(folder / STEPS)
    for longer, total in enumerate(sums):
        if abs(total + moves - said) <= SAME:
            return total - sums[-1], longer > 0
    raise _Unknown(f"by the states of the {words} the basin holds "
                   f"{sums[0] + moves:,.3f} mm, and by the balance "
                   f"{said:,.3f} mm")


def _ground(folder, given):
    """The cells of the basin by the files that the input in ``folder`` names;
    ``given`` has its values by their keys in small letters."""
    shape = tuple(int(given[f"number of {name}"])
                  for name in ("rows", "columns"))

    def the_map(key, kind):
        return _maps(folder / given[key], kind, shape)[0]

    def of(classes, values):
        """The numbers that the table has for the class of each cell."""
        known = np.unique(classes)
        return np.array([values(number) for number in known], "f8")[
            np.searchsorted(known, classes)].T

    def line(key):
        return lambda number: given[f"{key} {number}"].split()
    inside = the_map("basin mask file", "u1") != 0
    depth = the_map("soil depth file", "<f4").astype("f8")
    soils, plants = (the_map(f"{name} map file", "u1")[inside]
                     for name in ("soil", "vegetation"))
    zones = of(plants, line("root zone depths"))
    ends = np.cumsum([0 * zones[0], *zones,
                      depth[inside] - zones.sum(axis=0)], axis=0)
    cut, share = _channels(folder / given["stream map file"], depth,
                           float(given["grid spacing"]) ** 2)
    taken = share[inside] * np.diff(np.minimum(ends, cut[inside]), axis=0)
    pores, dry = (of(soils, line(key)).astype("f4")
                  for key in ("porosity", "wilting point"))
    return _Ground(
        inside, np.diff(ends, axis=0) - taken,
        np.vstack([[dry[-1]] * len(zones), 0 * dry[:1]]),
        np.vstack([pores, pores[-1:]]),
        of(plants, lambda number: [
            given[f"{layer} present {number}"].upper() == "TRUE"
            for layer in ("overstory", "understory")]).sum(axis=0))


def _channels(path, depth, area):
    """How deep the channels of each cell are cut, m, and the share of its
    ``area`` that they take. ``depth`` is that of the soil."""
    col, row, _, length, cut, width = np.array(
        [line.split()[:6] for line in path.read_text(
            encoding="utf-8").splitlines()
         if line.strip() and not line.startswith("#")], "f8").T
    here = row.astype(int), col.astype(int)
    cut = np.where(cut > depth[here], 0.95 * depth[here], cut)
    long, deep, wide = np.zeros((3, *depth.shape))
    for total, part in ((long, length), (deep, length * cut),
                        (wide, length * width)):
        np.add.at(total, here, part)
    return deep / np.where(long > 0, long, 1), wide / area


def _water(folder, ground, stamp, begins):
    """The water in the basin by the states with this date, mm: as DHSVM adds
    it up, with 8 bytes for the sum of the soil, and with 8 bytes for all."""
    layers, cells = ground.thick.shape
    soil, snow, plants = (
        _maps(folder / f"{kind}.{stamp}.bin", "<f4", ground.inside.shape,
              count)[:, ground.inside].astype("f8")
        for kind, count in ((SOIL, 2 * layers + 2), (SNOW_PACK, len(SNOW)),
                            (INTERCEPTION, None)))
    moist = _as_read(soil[:layers], ground) if begins else soil[:layers]
    # rain on each layer, snow on each layer, and one map more
    held = plants[:-1].clip(0).reshape(2, -1, cells).sum(axis=0)
    there = np.arange(len(held))[:, None] < ground.canopy
    stores = [part.T.ravel() for part in (
        moist * ground.thick, np.where(there, held, 0),
        snow[SNOW.index("Swq")], soil[-1])]
    # each partial sum is a number of 4 bytes, as in DHSVM
    short = [float(np.add.accumulate(part.astype("f4"), dtype="f4")[-1])
             for part in stores]
    long = [float(part.sum()) for part in stores]
    return [1000 * sum(total) / cells
            for total in (short, [long[0], *short[1:]], long)]


def _maps(path, kind, shape, count=1):
    """The maps in a file, all with this ``shape``: ``count`` of them, or as
    many as there are for None."""
    maps = np.frombuffer(path.read_bytes(), kind).reshape(-1, *shape)
    if count not in (None, len(maps)):
        raise ValueError(f"{path} has {len(maps)} maps, not {count}")
    return maps


def _as_read(moist, ground):
    """The moisture of the soil with which DHSVM begins where a state has
    ``moist``."""
    moist = np.maximum(moist, ground.least)
    full, more = np.ones(moist.shape[1], bool), np.zeros(moist.shape[1])
    for i in reversed(range(len(moist))):       # from the lowest layer up
        moist[i] += more / np.where(more > 0, ground.thick[i], 1)
        full &= moist[i] >= ground.pores[i]
        more = np.where(full, moist[i] - ground.pores[i], 0) * ground.thick[i]
        moist[i] = np.where(full, ground.pores[i], moist[i])
    return moist


def _moves(path):
    """The water that is on its way in the soil after the last step, mm."""
    try:
        head, *_, last = path.read_text(encoding="utf-8").splitlines()
        return 1000 * float(last.split()[head.split().index(MOVES)])
    except (OSError, ValueError, IndexError):
        raise _Unknown(f"{STEPS} does not have {MOVES} of the last step"
                       ) from None
