"""The channel network of the standard case, from routing results."""

import numpy as np
import pandas as pd

from casewright import segments
from casewright.routing import to_grass
from casewright.standard_case import Network


class NetworkError(Exception):
    """No usable channel network."""


def merge_short(parts, area, grid, shortest):
    """Join reaches shorter than ``shortest`` (m) to the largest reach above
    them; the other reaches that met there then enter the joined one.

    A reach takes those above it only until it is long enough. A short reach
    that starts at a channel head has nothing above it and stays. No channel
    cell is lost. Changes ``parts``, the segments of segments.build_segments.
    """
    def length(part):
        steps = zip(part["cells"], part["cells"][1:] + [part["succ"]])
        return sum(grid.dx if b is None else
                   np.hypot((a[1] - b[1]) * grid.dx, (a[0] - b[0]) * grid.dy)
                   for a, b in steps)

    above = {i: [] for i in range(len(parts))}
    for i, part in enumerate(parts):
        if part["down"] >= 0:
            above[part["down"]].append(i)
    gone = set()
    # From the outlets upwards, without the reaches that one below has taken.
    # Such a reach, visited again and short itself, took the reaches above it
    # along, and their cells were in no reach. From upstream to downstream no
    # cell is lost either, but a short reach then takes all that the reach
    # above it has gathered, and a row of short reaches becomes one reach.
    order = sorted(above, key=lambda i: area[parts[i]["cells"][-1]],
                   reverse=True)
    for i in order:
        if i in gone:
            continue
        part = parts[i]
        while length(part) < shortest:
            # those that enter at the first cell, not further down
            top = [j for j in above[i]
                   if parts[j]["succ"] == part["cells"][0]]
            if not top:
                break
            # the largest by drainage area; of equal ones the longest
            main = max(top, key=lambda j: (area[parts[j]["cells"][-1]],
                                           length(parts[j])))
            part["cells"] = parts[main]["cells"] + part["cells"]
            above[i].remove(main)
            for j in above[main]:
                parts[j]["down"] = i
            above[i] = above[i] + above[main]
            gone.add(main)
    new = {old: i for i, old in enumerate(
        k for k in range(len(parts)) if k not in gone)}
    parts[:] = [dict(parts[k], down=new.get(parts[k]["down"], -1))
                for k in new]


def build_network(flow, mask, elevation, grid, sources, shortest=0.0):
    """Split the channel cells inside ``mask`` into reaches.

    A reach starts at a channel head or below a confluence; IDs run from
    upstream to downstream. A reach whose last cell drains to no channel
    cell of the basin is an outlet. Reaches shorter than ``shortest`` (m)
    are joined to the one above, see merge_short.
    """
    channels = flow.channels & mask
    if not channels.any():
        raise NetworkError("the basin holds no channel cell; lower the "
                           "drainage area at which channels start")
    codes = to_grass(flow.direction)
    parts, _ = segments.build_segments(channels, codes)
    if shortest > 0:
        merge_short(parts, flow.drainage_area, grid, shortest)
    unknown = np.full(grid.shape, np.nan)           # slope comes later
    reaches, cells = segments.segment_attributes(
        parts, channels, codes, elevation, unknown, flow.drainage_area,
        grid.dx, grid.dy)
    reaches = pd.DataFrame(reaches).sort_values("segid", ignore_index=True)
    cells = pd.DataFrame(cells).sort_values(["segid", "seq"],
                                            ignore_index=True)
    # accumulation is an area already, so not segment_attributes' meanmsq
    end = flow.drainage_area[reaches.tail_row, reaches.tail_col]
    out = reaches.is_outlet == 1
    return Network(
        reaches=pd.DataFrame({
            "reach_id": reaches.segid, "downstream_id": reaches.downid,
            "routing_order": reaches["rank"], "length": reaches.length_m,
            "drainage_area": end}),
        channel_cells=pd.DataFrame({
            "reach_id": cells.segid, "sequence": cells.seq,
            "row": cells.row, "col": cells.col, "length": cells.length_m,
            "azimuth": cells.azimuth_deg}),
        outlets=pd.DataFrame({
            "reach_id": reaches.segid, "row": reaches.tail_row,
            "col": reaches.tail_col,
            "elevation": reaches.z_tail.astype("float64"),
            "drainage_area": end})[out].reset_index(drop=True),
        sources=tuple(sources),
        method=f"channel cells and directions from {flow.engine}")
