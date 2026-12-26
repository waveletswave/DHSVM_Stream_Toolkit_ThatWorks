"""Joining short reaches on Chiwawa and Camp Branch (T09).

    python scripts/acceptance/t09_short_reaches.py CHIWAWA [--write FOLDER]

CHIWAWA is the folder TestCase/Chiwawa/input of pnnl/DHSVM-PNNL at e6f333d,
as for t08_outlets.py. GRASS must be installed. Takes about a minute.

Both basins and both engines with several values of
`channels.shortest_reach_m`. A line gives the reaches, channel cells and
outlets, the longest reach, and how many reaches enter a joined reach below
its start, with the farthest of them. DHSVM adds the outflow of a reach to
the inflow of the next one (channel.c:522-523 at e6f333d) and routes all of
it over the whole length (channel.c:311-312, 508-512), so those reaches are
routed too far by that distance.

Exit status 1 if a channel cell is lost, if a network has not one outlet, if
a reach that is still short does not start at a channel head, or if a reach
took more of those above it than it needed.
"""

import argparse
import csv
import sys
from pathlib import Path

from t08_outlets import camp_branch, chiwawa

from casewright.basin import derive_basin
from casewright.network import build_network
from casewright.routing import ENGINES, downstream_cell, route

LIMITS = {"Chiwawa": (0, 180, 500, 1000, 2000),         # 90 m cells
          "Camp Branch": (0, 60, 100, 200, 400)}        # 28 m cells


def described(network, flow, pieces, shortest):
    """One line of the table, and what is wrong with the network."""
    reaches = network.reaches
    cells = network.channel_cells.sort_values(["reach_id", "sequence"])
    place = list(zip(cells.row, cells.col))
    # how far along its reach a cell lies
    along = dict(zip(place, cells.groupby("reach_id").length.cumsum()
                     - cells.length))
    ends = cells.groupby("reach_id").last()
    late = [along.get(downstream_cell(flow.direction, int(r), int(c)), 0)
            for r, c in zip(ends.row, ends.col)]
    late = [distance for distance in late if distance > 0]
    wrong = []
    if len(network.outlets) != 1:
        wrong.append(f"{len(network.outlets)} outlets")
    if len(cells) != len(pieces):
        wrong.append(f"{len(pieces) - len(cells)} channel cells are lost")
    fed = {downstream_cell(flow.direction, int(r), int(c)) for r, c in place}
    starts = cells[cells.sequence == 0]
    heads = {i for i, r, c in zip(starts.reach_id, starts.row, starts.col)
             if (r, c) not in fed}
    short = reaches.reach_id[reaches.length < shortest]
    if not set(short) <= heads:
        wrong.append(f"{len(set(short) - heads)} short reaches do not start "
                     "at a channel head")
    greedy = 0
    for _, part in cells.groupby("reach_id"):
        was = [pieces[cell] for cell in zip(part.row, part.col)]
        rest = part.length[[piece != was[0] for piece in was]].sum()
        greedy += rest >= shortest > 0
    if greedy:
        wrong.append(f"{greedy} reaches took more than they needed")
    line = {"shortest_reach_m": shortest, "reaches": len(reaches),
            "channel_cells": len(cells), "outlets": len(network.outlets),
            "longest_reach_km": f"{reaches.length.max() / 1000:.2f}",
            "enter_below_the_start": len(late),
            "farthest_km": f"{max(late, default=0) / 1000:.2f}"}
    return line, wrong


def lines():
    failed = False
    for name, (dem, grid, polygon, threshold) in (
            ("Chiwawa", chiwawa(Path(OPTIONS.chiwawa))),
            ("Camp Branch", camp_branch())):
        for engine in ENGINES:
            flow = route(dem, grid, threshold, engine)
            mask = derive_basin(flow, polygon, grid).mask
            pieces = None
            for shortest in LIMITS[name]:
                network = build_network(flow, mask, dem, grid, ("dem",),
                                        shortest)
                if pieces is None:          # the reaches before joining
                    cells = network.channel_cells
                    pieces = dict(zip(zip(cells.row, cells.col),
                                      cells.reach_id))
                line, wrong = described(network, flow, pieces, shortest)
                for problem in wrong:
                    failed = True
                    print(f"{name}, {engine}, {shortest} m: {problem}",
                          file=sys.stderr)
                yield {"basin": name, "engine": flow.engine, **line}
    if failed:
        raise SystemExit(1)


def main():
    rows = []
    try:
        for row in lines():
            rows.append(row)
            print(*row.values(), sep=" | ", flush=True)
    finally:
        if OPTIONS.write and rows:
            OPTIONS.write.mkdir(parents=True, exist_ok=True)
            with open(OPTIONS.write / "short_reaches.csv", "w",
                      newline="") as out:
                writer = csv.DictWriter(out, rows[0], lineterminator="\n")
                writer.writeheader()
                writer.writerows(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("chiwawa", help="TestCase/Chiwawa/input")
    parser.add_argument("--write", type=Path, help="folder for the table")
    OPTIONS = parser.parse_args()
    main()
