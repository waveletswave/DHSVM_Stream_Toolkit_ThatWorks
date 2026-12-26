"""The channel network of the standard case, from routing results."""

import numpy as np
import pandas as pd

from casewright import segments
from casewright.routing import to_grass
from casewright.standard_case import Network


class NetworkError(Exception):
    """No usable channel network."""


def build_network(flow, mask, elevation, grid, sources):
    """Split the channel cells inside ``mask`` into reaches.

    A reach starts at a channel head or below a confluence; IDs run from
    upstream to downstream. A reach whose last cell drains to no channel
    cell of the basin is an outlet.
    """
    channels = flow.channels & mask
    if not channels.any():
        raise NetworkError("the basin holds no channel cell; lower the "
                           "drainage area at which channels start")
    codes = to_grass(flow.direction)
    parts, _ = segments.build_segments(channels, codes)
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
