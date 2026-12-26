"""DHSVM's stream files from the network of a standard case.

stream.class.dat    ID  width  bank height  Manning's n  infiltration
stream.network.dat  ID  order  slope  length  class  down  [SAVE "name"]
stream.map.dat      col  row  ID  length  cut depth  width  aspect

DHSVM routes a reach with its slope and length and with the bank height and
Manning's n of its class; the width of a class is not used (channel.c:304-319
at e6f333d). Reaches whose bank heights agree to the centimetre and whose
Manning's n is the same share a class.

Numbers are written without exponents: DHSVM's reader does not know signed
ones (tableio.lex:67).
"""

from pathlib import Path

import numpy as np

from casewright.dhsvm.stream_files import check, write_network

MAX_ID = 65535      # unsigned short, channel.h:16
NEEDED = {"reaches": ("slope", "width", "bank_height", "manning_n"),
          "channel_cells": ("cut_depth",)}


class StreamFileError(Exception):
    """The network cannot be written for DHSVM."""


def write_streams(network, soil_depth, folder, save=None):
    """Write the three files into ``folder``. ``soil_depth`` is the map that
    DHSVM will read, on the grid of the case; ``save`` names reaches whose
    flow DHSVM writes, {reach_id: name}, besides the outlets."""
    folder = Path(folder)
    for table, columns in NEEDED.items():
        for column in columns:
            if column not in getattr(network, table).columns:
                raise StreamFileError(f"{table}.{column} is missing")
    reaches, cells = network.reaches, network.channel_cells
    if reaches.reach_id.max() > MAX_ID:
        raise StreamFileError(f"DHSVM has no reach IDs above {MAX_ID}")
    # compared as DHSVM will: the written number against a 4-byte float
    cut = np.array([float(f"{v:.4f}") for v in cells.cut_depth])
    depth = soil_depth[cells.row, cells.col].astype("float32")
    wrong = ~((cut > 0) & (cut <= depth))
    if wrong.any():
        raise StreamFileError(f"{int(wrong.sum())} channel cells have a cut "
                              "depth that is not above 0 or exceeds the "
                              "soil depth")

    bank = reaches.bank_height.round(2).clip(lower=0.01)
    groups = reaches.groupby([bank, reaches.manning_n], sort=True)
    classes = groups.ngroup() + 1
    segs = {}
    for item, cls in zip(reaches.itertuples(), classes):
        segs[item.reach_id] = dict(
            down=item.downstream_id, rank=item.routing_order,
            length=item.length, slope=round(item.slope, 5), cls=int(cls),
            width=item.width, height=item.bank_height,
            is_outlet=int(item.downstream_id == 0))
    by_reach = {reach: [dict(row=c.row, col=c.col) for c in part.itertuples()]
                for reach, part in cells.groupby("reach_id")}
    check(segs, by_reach, set(classes))

    folder.mkdir(parents=True, exist_ok=True)
    with open(folder / "stream.class.dat", "w") as f:
        f.write("#ID  Width   Bank      n  Infiltration\n")
        for i, ((height, manning), part) in enumerate(groups, start=1):
            f.write(f"{i:<4d}{part.width.mean():6.2f} {height:6.2f} "
                    f"{manning:6.4f} 0.0\n")
    write_network(segs, folder / "stream.network.dat")
    if save:
        _add_names(folder / "stream.network.dat", save)
    width = reaches.set_index("reach_id").width
    with open(folder / "stream.map.dat", "w") as f:
        f.write("#  Col   Row    ID     Length  CutDepth     Width"
                "     Aspect\n")
        rows = cells.sort_values(["reach_id", "sequence"])
        for c in rows.itertuples():
            f.write(f"{c.col:6d}{c.row:6d}{c.reach_id:6d}{c.length:11.4f}"
                    f"{c.cut_depth:10.4f}{width[c.reach_id]:10.4f}"
                    f"{int(round(c.azimuth)) % 360:11d}\n")


def _add_names(path, save):
    """Add SAVE "<name>" to reaches that have none."""
    left = dict(save)
    lines = []
    for line in path.read_text().splitlines():
        name = left.pop(int(line.split()[0]), None)
        if name is not None and "SAVE" not in line:
            line += f' SAVE "{name}"'
        lines.append(line)
    if left:
        raise StreamFileError(f"no reach {sorted(left)} to save")
    path.write_text("\n".join(lines) + "\n")
