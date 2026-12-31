"""Lower a DEM where the water of DHSVM finds no way to a channel.

    python lower_dem.py my_basin.yaml data/dem_lowered.tif
    python lower_dem.py my_basin.yaml data/dem_lowered.tif --leave X Y

A build for DHSVM stops where water would stay on the ground: on level ground,
in a pond, behind the embankment of a road, in a valley that is narrower than
a cell. This starts at the lowest cell of each such place, follows the flow
directions of the case to the first channel, and lowers every cell on the way
that is not below the one before it, by as little as it takes. So the water
passes a dam at the height of the pond. No other cell changes.

The DEM of the configuration stays as it is. The new one is on the grid of the
case, and a second file beside it, here data/dem_lowered_by.tif, has how far
each cell was lowered, in metres. No file is ever overwritten. At its end the
program prints the section `dem` for the new DEM, with what it was made of.

--leave is for a place where the water stays in the field too, a sinkhole or a
lake without an outlet. X and Y are those that the build and this program
print for it. Nothing changes there, nor at a place from which the water would
have to pass it. The option can be given more than once.
"""

import argparse
import sys
import tempfile
import textwrap
from dataclasses import replace
from pathlib import Path

import numpy as np
import rasterio
import yaml

from casewright.basin import BasinError, OutletError
from casewright.config import load_config
from casewright.dhsvm.directions import (dhsvm_targets, enough, numbers,
                                         stranded)
from casewright.routing import flow_graph
from casewright.terrain import elevations, terrain_case

STEP = np.float32(0.001)    # m, how far a cell lies below the one before it
ROUNDS = 20                 # at most
# The share of a basin that most basins in hills and mountains stay below, for
# cells of 30 and of 10 m, where channels begin at 0.1 km2. It grows with the
# root of that area, as seen from 0.05 to 1 km2
# (docs/audit/quick_start_2026_12_30.md)
MANY = {30: 0.05, 10: 0.10}
CHANNELS = 1e5              # m2


def stuck(case):
    """The places where DHSVM's water stays, as the build finds them: the
    number of the place for every cell, the lowest cell of each place, and
    what the build says of them. The last is the channel cells."""
    height = case.fields["elevation"].values
    mask = case.fields["basin_mask"].values == 1
    cells = case.network.channel_cells
    channel = np.zeros(mask.shape, bool)
    channel[cells.row, cells.col] = True
    place, loop = stranded(dhsvm_targets(height, mask, case.grid.dx), channel,
                           mask)
    cells = np.flatnonzero(loop)
    cells = cells[np.lexsort((height.flat[cells], place.flat[cells]))]
    _, first = np.unique(place.flat[cells], return_index=True)
    return (place.ravel(), cells[first],
            numbers(place, loop, mask, case.grid), channel.ravel())


def way(cell, below, channel):
    """The cells from ``cell`` on, down to the first one of a channel;
    ``below`` has the next cell of every cell."""
    cells = [cell]
    while not channel[cell] and below[cell] != cell:
        cell = below[cell]
        cells.append(cell)
    return cells


def cut(height, cells):
    """Lower each of the ``cells`` that is not below the one before it."""
    for last, cell in zip(cells, cells[1:]):
        if height[cell] >= height[last]:
            height[cell] = height[last] - STEP


def lowered(config, leave=()):
    """Lower the DEM of ``config`` until the water of every cell reaches a
    channel; ``leave`` has the x and y of the places that stay as they are.

    With a lower DEM a channel can begin elsewhere, and then the water stays
    where it did not before. So this looks again, as the next build will.

    Returns the grid, the elevation before and after, what the build says at
    first and at last, and the places. Each has what the build says of it,
    whether the water still stays there, whether ``leave`` names it, how many
    cells are lower on the way from there, and by how much at most.
    """
    case, _ = terrain_case(config, crop=False)
    grid, before = case.grid, case.fields["elevation"].values.ravel()
    leave = [cell_at(grid, x, y) for x, y in leave]
    places, first = [], None
    home = np.zeros(before.size, int)   # the place where a cell's water stays
    with tempfile.TemporaryDirectory() as folder:
        path = Path(folder) / "dem.tif"
        for _ in range(ROUNDS):
            place, pits, found, channel = stuck(case)
            first = first or found
            for number, pit in enumerate(pits, 1):
                if not home[pit]:
                    places.append({**found["places"][number - 1], "way": []})
                    home[(place == number) & (home == 0)] = len(places)
            below = flow_graph(case.fields["flow_direction"].values).idxs_ds
            height = case.fields["elevation"].values.flatten()
            left = [number for number in home[leave] if number]
            ways = [way(pit, below, channel) for pit in pits]
            ways = [cells for cells in ways
                    if not np.isin(home[cells], left).any()]
            if not ways:
                break
            for cells in ways:
                cut(height, cells)
                places[home[cells[0]] - 1]["way"] += cells
            write(path, grid, height)
            try:
                case, _ = terrain_case(replace(config, dem_path=path),
                                       crop=False)
            except (BasinError, OutletError) as error:
                why, *_ = str(error).split(". ")
                sys.exit("nothing is written: with these cells lower the "
                         f"river takes another way: {why}. Leave some of the "
                         "places as they are (--leave), or take the other "
                         "routing.engine")
        else:
            sys.exit(f"water still stays after {ROUNDS} rounds")
    for cell in leave:
        if not home[cell]:
            sys.exit("no water stays at x {:.1f} y {:.1f}".format(
                *grid.centres(*np.unravel_index(cell, grid.shape))))
    fall = np.nan_to_num(before - height)
    for number, place in enumerate(places, 1):
        cells = np.unique(np.array(place.pop("way"), int))
        place.update(left=number in home[pits], named=number in home[leave],
                     lowered=int((fall[cells] > 0).sum()),
                     deepest=float(fall[cells].max(initial=0)))
    return (grid, before.reshape(grid.shape), height.reshape(grid.shape),
            first, found, places)


def usual(size, area):
    """The share that most basins in hills and mountains stay below, if a
    channel begins where ``area`` m2 drain to it. It is known for two sizes of
    a cell, and the one nearer to ``size``, in m, comes first."""
    known = min(MANY, key=lambda cell: abs(cell - size))
    return known, round(MANY[known] * (area / CHANNELS) ** 0.5, 2)


def note(share, size, area):
    """What to say where the water of this share of a basin stays, if there
    is something to say."""
    known, most = usual(size, area)
    if share > most:
        return (f"note: with cells of {known} m and channels that begin at "
                f"{area / 1e6:.3g} km2 most basins in hills and mountains "
                f"have less than {most:.0%}. Here water may well stay in the "
                "field too. Look at the land before you use the new DEM")


def cell_at(grid, x, y):
    """The number of the cell with the point x, y in it."""
    row, col = int((grid.north - y) // grid.dy), int((x - grid.west)
                                                     // grid.dx)
    if not (0 <= row < grid.rows and 0 <= col < grid.cols):
        sys.exit(f"x {x:.1f} y {y:.1f} is not on the DEM")
    return row * grid.cols + col


def named(path, folder):
    """``path`` as a configuration in ``folder`` can have it."""
    path, folder = path.absolute(), folder.absolute()
    return path.relative_to(folder) if path.is_relative_to(folder) else path


def section(config, path, count, deepest):
    """The section dem for the new DEM at ``path``, in which ``count`` cells
    are lower, by ``deepest`` m at most. For the package it is a file of the
    user, so a case can know only from here what it was made of."""
    old = elevations(config)
    _, version, licence = config.dem_source
    if old.map is not None:
        licence = old.source.licence
        version = ", ".join(f"{tile} of {day}"
                            for tile, day in old.map.days.items())
    said = {"map": "file", "path": str(path),
            "source": f"{old.source.title}, in cells of "
                      f"{config.resolution:g} m, {count} of them lowered by "
                      f"up to {deepest:.3f} m with docs/examples/lower_dem.py "
                      "of casewright",
            "version": version, "licence": licence}
    return textwrap.indent(yaml.safe_dump(
        {key: value for key, value in said.items() if value},
        sort_keys=False, allow_unicode=True, width=1000), "  ")


def write(path, grid, values):
    with rasterio.open(path, "w", driver="GTiff", dtype="float32", count=1,
                       height=grid.rows, width=grid.cols, crs=grid.crs,
                       transform=grid.transform, nodata=np.nan) as out:
        out.write(values.reshape(grid.shape), 1)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("configuration", type=Path)
    parser.add_argument("dem", type=Path, help="the new DEM, a GeoTIFF")
    parser.add_argument("--leave", nargs=2, type=float, action="append",
                        default=[], metavar=("X", "Y"),
                        help="a place where the water may stay")
    args = parser.parse_args()
    by = args.dem.with_name(f"{args.dem.stem}_by.tif")
    for path in (args.dem, by):
        if path.exists():
            sys.exit(f"{path} exists, and no file is overwritten. Give the "
                     "new DEM another name")
    config = load_config(args.configuration)
    grid, before, after, first, last, places = lowered(config, args.leave)
    if not places:
        print("from every cell of the basin the water reaches a channel; "
              "nothing is lowered")
        return
    fall = np.nan_to_num(before - after)
    lower = (fall > 0).sum()
    if lower:
        write(args.dem, grid, after)
        write(by, grid, np.where(fall > 0, fall, np.nan))
    share, count = first["stranded_share"], len(first["places"])
    print(f"the water of {first['stranded_cells']} basin cells, {share:.2%} "
          f"of the basin, stayed in {count} place{'s' * (count > 1)}"
          + (f", and in {len(places) - count} more when these were open"
             if len(places) > count else ""))
    print(f"{lower} cells are lower now. The places, the deepest cut first:"
          if lower else
          "no cell is lower, and no file is written. The places:")
    for place in sorted(places, key=lambda p: (p["left"], -p["deepest"])):
        cells = place["cells"]
        if place["named"]:
            what = "left as it is" + (
                "" if place["left"] else
                ", and yet its water has a way now that other cells are lower")
        elif place["left"]:
            what = ("left as it is, because its water would pass a place that "
                    "is left")
        else:
            what = (f"{place['lowered']} lower on the way from there, by "
                    f"{place['deepest']:.3f} m at most")
        print(f"  x {place['x']:.1f} y {place['y']:.1f}: {cells} "
              f"cell{'s' * (cells > 1)}; {what}")
    said = note(share, grid.dx, config.routing.channel_area)
    if said and lower:
        print(said)
    if last["stranded_cells"]:
        print("for the places that are left give routing.max_stranded_share: "
              f"{enough(last['stranded_cells'], last['basin_cells']):g}")
    if lower:
        print(f"wrote {args.dem} and {by}, which has how far each cell was "
              "lowered")
        print("write this in the configuration, in place of all that it has "
              "under dem:")
        print(section(config, named(args.dem, args.configuration.parent),
                      lower, fall.max()), end="")


if __name__ == "__main__":
    main()
