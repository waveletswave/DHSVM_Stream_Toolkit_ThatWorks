"""Draw the figures that show a user how Forktail works, from two real cases.

    python scripts/figures/draw.py FOLDER [FIGURE ...] [--to docs/figures]

    overview        the whole way, from a boundary to the check report
    terrain         how the basin and its channels are found,
    ground          what the soil map and the land cover become,
    weather         and what a cell of the weather brings: the second step of
                    the overview in three figures
    stuck_water     why a build stops where water stays on the ground, and
                    what docs/examples/lower_dem.py does about it

The first four show Chiwawa River in Washington and the last one Cane Creek in
North Carolina (cases.py). FOLDER keeps the two cases and what they download,
90 MB. The first run makes it and needs the network. All numbers that a figure
says are taken from the cases while it is drawn. It is shown 900 pixels wide
and saved with twice as many. Needs matplotlib, which the package itself does
not: pip install -e ".[analysis]".
"""

import argparse
import re
import sys
from datetime import datetime, timedelta, timezone
from pathlib import Path

import numpy as np
import yaml
from cases import ROOT, built, configuration
from matplotlib.collections import PolyCollection
from matplotlib.colors import to_rgb
from matplotlib.patches import Rectangle
from pyproj import Transformer
from relief import LAND, PLANTS, RAIN, SOIL, Relief, class_colors
from sheet import (ARROW, AXIS, INK, MARK, OURS, OURS_DARK, PAPER, POINT,
                   SMALL, SOFT, STEPS, WATER, Map, Sheet, ramp, shade)

from forktail.dhsvm.directions import dhsvm_targets, stranded
from forktail.standard_case import read_case
from forktail.terrain import read_polygon, terrain_case

sys.path.insert(0, str(ROOT / "docs" / "examples"))
from lower_dem import lowered  # noqa: E402

WIDTH = 900
BOLD, GREY = {"weight": 600}, {"color": SOFT}
# the four columns of the figures of a step: left edges, width, top, and the
# part of Chiwawa's map that is shown
COLUMNS, WIDE, TOP = (12, 236, 460, 684), 204, 100
PART = (17, 465, 13, 362)
TALL = WIDE * (PART[1] - PART[0]) / (PART[3] - PART[2])
DEPTH = ramp("#f7efe0", "#e6c79a", "#c08a54", "#8a5230", "#4f2a17")
AREA = ramp("#eef4fb", "#c3dbf4", "#77aee6", "#1b64be", "#0e3d7e")


class Land:
    """The terrain of a case with the land around it."""

    def __init__(self, config, raise_=1.5):
        self.config = config
        self.case, _ = terrain_case(config, crop=False)
        self.grid = self.case.grid
        self.z = self.of("elevation").astype(float)
        self.inside = self.of("basin_mask") == 1
        cells = self.case.network.channel_cells
        self.channel = np.zeros(self.grid.shape, bool)
        self.channel[cells.row, cells.col] = True
        self.light = shade(self.z, self.grid, raise_)
        # the land around the basin
        self.pale = np.repeat(np.clip(0.93 + 0.17 * (np.clip(
            self.light, 0.3, 1.5) - 1), 0.6, 1), 3, axis=2)
        low, high = self.z[self.inside].min(), self.z[self.inside].max()
        self.height = np.clip((np.nan_to_num(self.z) - low) / (high - low), 0,
                              1)

    def of(self, name):
        return self.case.fields[name].values

    def only(self, color):
        """``color`` in the basin, and the land around it pale."""
        return np.where(self.inside[..., None], color, self.pale)

    def around(self, case, values):
        """``values`` of the grid of ``case``, which is a part of this one, on
        this grid; 0 elsewhere."""
        row = round((self.grid.north - case.grid.north) / self.grid.dy)
        col = round((case.grid.west - self.grid.west) / self.grid.dx)
        out = np.zeros((*self.grid.shape, *values.shape[2:]))
        out[row:row + case.grid.rows, col:col + case.grid.cols] = values
        return out


def overview(folder):
    """The whole way in one figure."""
    config = built(folder, "chiwawa")
    case = read_case(config.output_dir / "standard_case")
    sheet = Sheet(WIDTH, 648)

    # 1: what a user gives
    x = 14
    sheet.head(x, 34, 1, "You provide")
    sheet.command(x, 64, "forktail init")
    ring = np.array(read_polygon(config.basin_polygon, config.crs)[0]
                    .exterior.coords)
    scale = 176 / np.ptp(ring[:, 1])
    sheet.shape(np.c_[x + 2 + (ring[:, 0] - ring[:, 0].min()) * scale,
                      96 + (ring[:, 1].max() - ring[:, 1]) * scale],
                "#e9e3fa", OURS, 1.8)
    sheet.text(x + 100, 124, "the basin\nboundary", **BOLD)
    sheet.text(x + 100, 162, "any vector\nformat", **GREY)
    sheet.text(x, 312, "one configuration file", **BOLD)
    # the lines are those of the case
    given = yaml.safe_load((folder / "chiwawa/forktail.yaml").read_text())
    lines = []
    for name, keys in (("case", ["name"]), ("basin", ["polygon"]),
                       ("grid", ["crs", "resolution"]), ("period", ["start"])):
        lines += [f"{name}:", *(f"  {key}: {given[name][key]}"
                                for key in keys)]
    lines.append("  ...")
    sheet.box(x, 324, 198, 16.4 * len(lines) + 16, PAPER)
    for i, line in enumerate(lines):
        sheet.text(x + 10, 345 + i * 16.4, line, SMALL,
                   INK if line.startswith(" ") else OURS_DARK, mono=True)
    sheet.text(x, 532, "In the conterminous US\nForktail downloads all\n"
               "the rest. Your own files\nwork as well.", **GREY)

    # 2: what Forktail makes of it
    x, wide = 246, 408
    sheet.head(x, 34, 2, "Forktail downloads and builds")
    sheet.command(x, 64, "forktail build")
    relief = Relief(case, right=148, tilt=38, width=2 * wide, raise_=1.6)
    for i, (name, source, layer) in enumerate((
            ("Weather", "AORC (NOAA), hourly, 800 m", relief.weather),
            ("Vegetation", "Annual NLCD (USGS), 30 m", relief.plants),
            ("Soil", "SOLUS100 (USDA), 100 m", relief.soil),
            ("Terrain and channels", "3DEP (USGS), 10 m", relief.terrain))):
        y = 86 + 131 * i
        sheet.picture(layer(), x, y, wide)
        below = y + (96 if i < 3 else 120)
        sheet.text(x + 2, below, name, **BOLD)
        sheet.text(x + 2, below + 17, source, **GREY)

    # 3: the run is the user's
    x, wide = 700, 188
    sheet.head(x, 34, 3, "You run a model")
    for y, color, name, to, words, command in (
            (52, "#257de0", "DHSVM", "output/dhsvm/", "input file, maps, "
             "channels,\nweather, initial state", "DHSVM INPUT"),
            (188, "#f47230", "EF5/CREST", "output/ef5/", "control file, "
             "terrain,\nweather grids, parameters", "ef5 control.txt")):
        sheet.box(x, y, wide, 126)
        sheet.box(x, y, 5, 126, color, "none", 0, 2.4, z=2)
        sheet.text(x + 16, y + 23, name, **BOLD)
        sheet.text(x + wide - 10, y + 23, to, SMALL, SOFT, mono=True,
                   ha="right")
        sheet.text(x + 16, y + 45, words, **GREY)
        sheet.command(x + 14, y + 104, command, ours=False)
    dashed = {"linestyle": (0, (4, 3))}
    sheet.box(x, 324, wide, 30, "white", AXIS, 1.1, **dashed)
    sheet.text(x + 16, 339, "+ another model", color=SOFT, va="middle")

    # 4: what Forktail says of the case and the run
    y = 418
    sheet.head(x, y, 4, "Forktail checks it")
    sheet.command(x, y + 30, "forktail report")
    sheet.box(x, y + 54, wide, 152)
    sheet.text(x + 14, y + 79, "Check report", **BOLD)
    for i, line in enumerate(("basin and outlet", "water that gets stuck",
                              "sunlight and clock", "water balance",
                              "flow at the outlet")):
        at = y + 103 + 21 * i
        sheet.ax.plot([x + 15, x + 18.5, x + 25],
                      [at - 5, at - 1.2, at - 9.5], color=OURS, lw=1.5,
                      solid_capstyle="round", solid_joinstyle="round",
                      zorder=4)
        sheet.text(x + 34, at, line)

    # from one to the next
    sheet.arrow((216, 340), (241, 340))
    sheet.ax.plot([658, 668, 668, 658], [96, 96, 612, 612], color=OURS,
                  lw=2.2 * POINT, solid_joinstyle="miter")
    sheet.arrow((668, 115), (696, 115))
    sheet.arrow((668, 251), (696, 251))
    sheet.ax.plot([668, 696], [339, 339], color=AXIS, lw=1.1 * POINT, **dashed)
    sheet.arrow((x + wide / 2, 364), (x + wide / 2, 392))
    return sheet


def columns(sheet, titles, words, y):
    """The titles of the four columns and the words below them."""
    for x, title, below in zip(COLUMNS, titles, words):
        sheet.text(x, TOP - 36, title, **BOLD)
        sheet.text(x, y, below, **GREY)


def terrain(folder):
    """From the elevations to the channels."""
    land = Land(built(folder, "chiwawa"))
    case, grid, config = land.case, land.grid, land.config
    area, direction = land.of("drainage_area"), land.of("flow_direction")
    outlet = case.network.outlets.iloc[0]
    overlap = case.checks["basin.outline"].found["overlap"]
    sheet = Sheet(WIDTH, 462)
    sheet.head(12, 32, 2, "Terrain and channels")
    columns(sheet, (
        "Your boundary on the\nelevation map",
        "Water takes the steepest\nway down",
        "All land upstream of the\noutlet is the basin",
        "A channel begins where\nenough land drains"), (
        f"3DEP of the USGS, its 10 m\ncells averaged to {grid.dx:g} m",
        "The small square, cell by cell.\nA wider arrow carries more\nwater; "
        "blue is a channel",
        f"{outlet.drainage_area / 1e6:.0f} km², found from the\nelevations. "
        f"It overlaps your\nboundary by {overlap:.1%}",
        f"Here {config.routing.channel_area / 1e6:g} km². Each of the\n"
        f"{len(case.network.reaches)} reaches gets its slope,\nwidth and bank "
        "height"), 406)

    # the elevations, the boundary, and where the next picture lies
    color = LAND(land.height)[..., :3] * land.light
    a = Map(sheet, grid, COLUMNS[0], TOP, WIDE, PART)
    a.image(color)
    ring = np.array(read_polygon(config.basin_polygon, grid.crs)[0]
                    .exterior.coords)
    for over, line, z in (("white", 2.6, 3), (OURS, 1.5, 4)):
        a.ax.plot(*a.place(*ring.T), color=over, lw=line, zorder=z)
    window = top, end, left, right = 42, 51, 108, 115
    a.ax.fill([left - 4, right + 3, right + 3, left - 4],
              [top - 4, top - 4, end + 3, end + 3], color="white", zorder=6)
    a.frame(window, 1.1, z=7)
    for over, line in (("white", 2.6), (INK, 0.9)):
        a.ax.plot([right - 0.5, PART[3] + (COLUMNS[1] - COLUMNS[0] - WIDE)
                   / a.scale], [(top + end - 1) / 2] * 2, color=over, lw=line,
                  zorder=5, clip_on=False)

    # the way of the water from cell to cell
    b = Map(sheet, grid, COLUMNS[1], TOP, WIDE, window)
    piece = land.z[top:end, left:right]
    b.image(LAND(np.clip((land.z - piece.min()) / np.ptp(piece), 0, 1) * 0.85
                 + 0.05)[..., :3] * 0.86 + 0.14, smooth=False)
    b.flow(lambda *cell: STEPS[int(direction[cell])], lambda *cell: (
        WATER if land.channel[cell] else ARROW,
        0.9 * (0.8 + 2.6 * np.sqrt(area[cell] / 2e6))))

    # what drains to the outlet, and the channels
    c = Map(sheet, grid, COLUMNS[2], TOP, WIDE, PART)
    cell = grid.dx * grid.dy
    c.image(land.only(AREA(np.nan_to_num(np.clip(
        np.log(area / cell) / np.log(outlet.drainage_area / cell), 0, 1)))[
            ..., :3]))
    c.edge(land.inside, 0.9)
    d = Map(sheet, grid, COLUMNS[3], TOP, WIDE, PART)
    d.image(land.only(color * 0.72 + 0.28))
    d.channels(case, 0.5, 1.9)
    d.edge(land.inside, 0.7)
    for map_ in (c, d):
        map_.ax.plot(outlet.col, outlet.row, "o", ms=6.5, mfc=MARK,
                     mec="white", mew=1, zorder=7, clip_on=False)
    c.ax.text(outlet.col - 13, outlet.row + 7, "outlet", color=MARK,
              fontsize=SMALL * POINT, ha="right", va="center", zorder=8,
              **BOLD)
    for x, map_ in zip(COLUMNS, (a, None, c, d)):
        if map_:
            sheet.scale_bar(map_, x, 382, 5)
    return sheet


def ground(folder):
    """What the soil map and the land cover become."""
    config = built(folder, "chiwawa")
    case, land = read_case(config.output_dir / "standard_case"), Land(config)
    inside = case.fields["basin_mask"].values == 1

    def share(name):
        """How much of the basin each class has, the largest first."""
        number = case.fields[f"{name}_class"].values[inside]
        classes = getattr(case, name).classes
        return sorted(((float(np.mean(number == i)), kind.name)
                       for i, kind in enumerate(classes, 1)), reverse=True)
    most, name = share("soil")[0]
    if most < 0.9 or name != "sandy_loam":
        sys.exit(f"the soil is not mostly sandy loam: {name}, {most:.0%}")
    sheet = Sheet(WIDTH, 496)
    sheet.head(12, 32, 2, "Soil and vegetation")
    columns(sheet, (
        "Sand, silt and clay give\nthe soil class",
        "Soil is thin on steep\nand high ground",
        "Land cover gives the\nvegetation class",
        "Each class has its own\nleaf area and height"), (
        "SOLUS100 of the USDA, 100 m.\nThe class, here mostly sandy\nloam, "
        "brings its table values",
        "PNNL's formula of slope and\nelevation, between the two\ndepths that "
        "you set",
        "Annual NLCD of the USGS,\n30 m, for the year that you\nname, here "
        f"{config.vegetation.year}",
        "Like albedo, roots and stomatal\nresistance, these are table\n"
        "values, not calibrated"), TOP + TALL + 78)

    # the clay, the depth and the vegetation classes
    for x, field, colors, low, high, ticks, words in (
            (COLUMNS[0], "clay", SOIL, 3, 14, (4, 8, 12), "% clay"),
            (COLUMNS[1], "soil_depth", DEPTH, 2, 5, (2, 3, 4, 5), "m deep")):
        values = np.nan_to_num(land.around(case, case.fields[field].values))
        color = colors(np.clip((values - low) / (high - low), 0, 1))[..., :3]
        map_ = Map(sheet, land.grid, x, TOP, WIDE, PART)
        map_.image(land.only(color * (1 + 0.35 * (land.light - 1))))
        map_.edge(land.inside, 0.7)
        sheet.color_bar(x + 4, TOP + TALL + 14, 128, colors, low, high, ticks,
                        words)
    map_ = Map(sheet, land.grid, COLUMNS[2], TOP, WIDE, PART)
    map_.image(land.only(land.around(case, class_colors(case))
                         * (1 + 0.5 * (land.light - 1))))
    map_.edge(land.inside, 0.7)
    for i, (_, name) in enumerate(share("vegetation")[:6]):
        x = COLUMNS[2] + 116 * (i // 3)
        y = TOP + TALL + 12 + 15.5 * (i % 3)
        sheet.ax.add_patch(Rectangle((x, y), 11, 10, facecolor=PLANTS[name],
                                     edgecolor=AXIS, linewidth=0.5))
        sheet.text(x + 16, y + 9.4, name.replace("_", " ").replace(
            "ice snow", "ice and snow"), SMALL, SOFT)

    # what a class brings
    x = COLUMNS[3]
    sheet.text(x, TOP + 10, "leaf area index, top layer", SMALL, SOFT)
    ax = sheet.chart(x + 20, TOP + 22, WIDE - 20, TALL - 40)
    ax.set_xlim(1, 12)
    ax.set_ylim(0, 4.6)
    ax.set_xticks([1, 4, 7, 10], ["Jan", "Apr", "Jul", "Oct"])
    ax.get_xticklabels()[0].set_ha("left")
    ax.set_yticks(range(5))
    kinds = {kind.name: kind for kind in case.vegetation.classes}
    for name, x, y, words, color, ink, side in (
            ("evergreen_forest", 1.2, 4.13, "evergreen forest, {:g} m tall",
             PLANTS["evergreen_forest"], "#2f6a48", "left"),
            ("woody_wetland", 4.55, 2.32, "woody\nwetland,\n{:g} m tall",
             PLANTS["woody_wetland"], "#23766f", "right"),
            ("shrub", 6.55, 0.55, "shrub,\n{:g} m tall", "#bda24f", "#8a6d1f",
             "center")):
        values = kinds[name].values[kinds[name].canopy[0]]
        ax.plot(range(1, 13), values["lai"], lw=2.3, color=color,
                solid_joinstyle="round", clip_on=False, zorder=3)
        ax.text(x, y, words.format(values["height"]), color=ink, weight=500,
                fontsize=SMALL * POINT, ha=side, va="bottom", zorder=2,
                linespacing=1.25, bbox=dict(facecolor="white", pad=0.6,
                                            edgecolor="none"))
    return sheet


def weather(folder):
    """The cells of the weather and what one of them brings."""
    config = built(folder, "chiwawa")
    case, land = read_case(config.output_dir / "standard_case"), Land(config)
    f, grid = case.forcing, land.grid
    to_map = Transformer.from_crs(f.crs, grid.crs, always_xy=True)
    rows, cols = np.nonzero(f.needed)
    total = np.nansum(f.values["precipitation"], axis=0)[rows, cols]
    sheet = Sheet(WIDTH, 474)
    sheet.head(12, 32, 2, "Weather")

    # the cells that serve the basin, with their precipitation
    low, high = 100, 950
    a = Map(sheet, grid, COLUMNS[0], TOP, WIDE, PART)
    a.image(land.pale)
    half = (f.x[1] - f.x[0]) / 2, (f.y[1] - f.y[0]) / 2
    corners = [np.c_[a.place(*to_map.transform(
        f.x[cols] + over * half[0], f.y[rows] + up * half[1]))]
        for over, up in ((-1, -1), (1, -1), (1, 1), (-1, 1))]
    a.ax.add_collection(PolyCollection(
        np.stack(corners, 1), facecolors=RAIN((total - low) / (high - low)),
        edgecolors="white", linewidths=0.45, zorder=2))
    a.edge(land.inside, 0.8)
    sheet.text(COLUMNS[0], TOP - 36, "Each weather cell becomes\na DHSVM "
               "station", **BOLD)
    sheet.color_bar(COLUMNS[0] + 4, TOP + TALL + 14, 128, RAIN, low, high,
                    (200, 500, 800), "mm")
    sheet.text(COLUMNS[0], TOP + TALL + 62, "Precipitation of October and\n"
               f"November 2012 in {len(total)} cells\nof AORC (NOAA), 800 m",
               **GREY)

    # one of them, in the middle, as DHSVM gets it
    x, y = to_map.transform(f.x[cols], f.y[rows])
    one = np.argmin(np.hypot(x - 664500, y - 5322500))
    row, col = rows[one], cols[one]
    a.ax.plot(*a.place(x[one], y[one]), "^", ms=7.5, mfc="#f2a600", mec=INK,
              mew=0.8, zorder=6)
    text = (config.output_dir / "dhsvm" / "INPUT").read_text()
    number = re.search(rf"Station Name (\d+) = cell_{row}_{col}\n", text)[1]
    height = float(re.search(rf"Elevation {number} = (\S+)", text)[1])
    first, days = datetime(2012, 10, 10, tzinfo=timezone(
        timedelta(hours=config.dhsvm.meridian / 15))), 8
    begin = int((first - f.start) / f.step)
    hours = np.arange(24 * days + 1) / 24
    sheet.text(COLUMNS[1], TOP - 36, "It brings six variables, hour by hour",
               **BOLD)
    sheet.text(COLUMNS[1], TOP - 18, "Here the cell with the mark, on ground "
               f"{height:,.0f} m high, {first.day} to {first.day + days - 1} "
               f"{first:%B %Y}", **GREY)
    for i, (name, words, lowest, highest, step) in enumerate((
            ("air_temperature", "air temperature, °C", 0, 16, 8),
            ("relative_humidity", "relative humidity, %", 0, 100, 50),
            ("wind_speed", "wind speed, m/s", 0, 12, 6),
            ("shortwave", "shortwave radiation, W/m²", 0, 600, 300),
            ("longwave", "longwave radiation, W/m²", 200, 400, 100),
            ("precipitation", "precipitation, mm/h", 0, 8, 4))):
        values = f.values[name][begin:begin + 24 * days, row, col]
        if values.min() < lowest or values.max() > highest:
            sys.exit(f"{name} leaves its chart: {values.min():.3g} to "
                     f"{values.max():.3g}")
        x, y = COLUMNS[1 + i % 3], TOP + 22 + 144 * (i // 3)
        sheet.text(x, y - 12, words)
        ax = sheet.chart(x + 26, y, WIDE - 26, 96)
        ax.set_xlim(0, days)
        ax.set_ylim(lowest, highest)
        ax.set_yticks(np.arange(lowest, highest + 1, step))
        every = range(0, days + 1, 2)
        ax.set_xticks(every, [first.day + day for day in every] if i > 2
                      else [])
        if name == "precipitation":
            ax.bar(hours[:-1] + 1 / 48, values, 1 / 24, color="#3f7fce",
                   linewidth=0)
        else:
            ax.step(hours, np.r_[values, values[-1]], where="post",
                    color="#3c669e", lw=1.3)
    sheet.text(COLUMNS[1], TOP + TALL + 62, "DHSVM reads all six at every "
               "station. For EF5, Forktail makes grids of them: precipitation,"
               "\nevapotranspiration and, with snow, air temperature. Your "
               "own stations or grids work too.", **GREY)
    return sheet


def stuck_water(folder):
    """Water that DHSVM would leave on the ground, and how it gets out."""
    land = Land(configuration(folder, "cane_creek"), raise_=4)
    grid, z, inside = land.grid, land.z, land.inside
    target = dhsvm_targets(z, inside, grid.dx)
    place, loop = stranded(target, land.channel, inside)
    target = target.reshape(grid.shape)
    _, _, after, first, _, _ = lowered(land.config)
    fall = np.nan_to_num(z - after)
    # the largest place: down to where its water stays, and on to the channel
    way = [(233, 210), (234, 209), (235, 208), (236, 207), (236, 206),
           (235, 205), (235, 204)]
    stay, sill = way[2], way[3]
    if place[stay] != 1 or not loop[stay] or not land.channel[sill]:
        sys.exit("the largest place of Cane Creek is not where it was")
    high = f"{z[sill] - z[stay]:.1f} m"
    sheet = Sheet(WIDTH, 490)
    sheet.head(12, 32, 2, "When the build stops: water that gets stuck")

    # where the water stays
    rows, cols = np.nonzero(inside)
    part = rows.min() - 5, rows.max() + 6, cols.min() - 5, cols.max() + 6
    color = land.only(LAND(land.height * 0.8)[..., :3] * land.light * 0.5
                      + 0.5)
    color[place > 0] = to_rgb(MARK)
    a = Map(sheet, grid, 12, TOP, WIDE, part)
    a.image(color)
    a.edge(inside, 0.8)
    a.channels(land.case, 0.5, 1.5)
    window = top, end, left, right = 231, 240, 204, 214
    a.ax.fill([left - 2, right + 1, right + 1, left - 2],
              [top - 2, top - 2, end + 1, end + 1], color="white", zorder=5)
    a.ax.imshow(np.clip(color, 0, 1)[top:end, left:right], extent=(
        left - 0.5, right - 0.5, end - 0.5, top - 0.5), zorder=6,
        aspect="auto")
    a.limits()
    a.frame(window, 1, z=7)

    # the largest of these places, cell by cell
    x, wide = 242, 312
    b = Map(sheet, grid, x, TOP, wide, window)
    piece = z[top:end, left:right]
    tint = LAND(np.clip((np.nan_to_num(z) - piece.min()) / np.ptp(piece), 0, 1)
                * 0.8 + 0.05)[..., :3] * 0.7 + 0.3
    tint[place > 0] = tint[place > 0] * 0.35 + 0.65 * np.array(
        [0.97, 0.83, 0.8])
    tint[loop] = to_rgb("#e58d83")
    b.image(tint, smooth=False)

    def step(row, col):
        if inside[row, col]:
            down, over = divmod(target[row, col], grid.cols)
            return down - row, over - col

    def look(*cell):
        if land.channel[cell]:
            return WATER, 2.0
        return (MARK, 2.6) if loop[cell] else (ARROW, 1.0)
    b.flow(step, look)

    # the way from the side, before and after
    left = x + wide + 26
    before, now = (np.array([height[cell] for cell in way])
                   for height in (z, after))
    floor = 203
    ax = sheet.chart(left + 42, TOP, WIDTH - 54 - left, b.height)
    ax.set_xlim(-0.5, len(way) - 0.5)
    ax.set_ylim(floor, 208)
    ax.set_xticks([])
    ax.set_yticks(range(floor, 209), [*range(floor, 208), "208 m"])
    at = np.arange(len(way))
    ax.bar(at, now - floor, 1, floor, color="#cdb79f", linewidth=0, zorder=2)
    ax.plot(np.repeat(np.arange(len(way) + 1) - 0.5, 2)[1:-1],
            np.repeat(before, 2), color="#6f5a48", lw=1.6, zorder=4,
            solid_joinstyle="miter")
    ax.bar(2, before[3] - before[2], 1, before[2], color="#e58d83",
           linewidth=0, zorder=3)
    ax.bar(3, before[3] - now[3], 1, now[3], facecolor="white",
           edgecolor=OURS, linewidth=1.2, hatch="/////", zorder=5)
    for i in at[3:]:
        ax.plot([i - 0.5, i + 0.5], [now[i]] * 2, color=WATER, lw=3, zorder=6,
                solid_capstyle="butt")
    for px, py, words, ink, side in (
            (1.6, 206.06, "water stays", MARK, "left"),
            (2.9, before[3] + 0.12, f"{high} too high", OURS_DARK, "left"),
            (6.45, now[-1] + 1.0, "channel", WATER, "right")):
        ax.text(px, py, words, fontsize=SMALL * POINT, color=ink, ha=side,
                va="bottom", **BOLD)

    y = TOP + a.height + 24
    share = first["stranded_share"]
    for px, title, words in (
            (12, "Water that reaches no\nchannel stays on the ground",
             f"Cane Creek, North Carolina:\n{first['stranded_cells']} of "
             f"{first['basin_cells']:,} cells, {share:.1%},\nin "
             f"{len(first['places'])} places. The build stops\nand names "
             "them"),
            (x, "Two cells pass the water\nto each other",
             "The channel begins in the next cell, but that\nlies "
             f"{high} higher. So DHSVM keeps the\nwater of "
             f"{(place == 1).sum()} cells on the ground, and says\nnothing"),
            (left, f"One cell lowered by {fall[sill]:.1f} m\nlets it out",
             f"lower_dem.py finds such cells, here {(fall > 0).sum()}, and\n"
             f"lowers them, by {fall.max():.2f} m at most. Look at the\n"
             "places first: in a lake or a sinkhole water\ndoes stay")):
        sheet.text(px, TOP - 36, title, **BOLD)
        sheet.text(px, y, words, **GREY)
    return sheet


FIGURES = {figure.__name__: figure for figure in (
    overview, terrain, ground, weather, stuck_water)}


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("folder", type=Path)
    parser.add_argument("figure", nargs="*", help=", ".join(FIGURES))
    parser.add_argument("--to", type=Path, default=ROOT / "docs" / "figures")
    args = parser.parse_args()
    for name in args.figure:
        if name not in FIGURES:
            parser.error(f"no figure {name}; there are {', '.join(FIGURES)}")
    args.to.mkdir(parents=True, exist_ok=True)
    for name in args.figure or FIGURES:
        FIGURES[name](args.folder).save(args.to / f"{name}.png")
        print(f"wrote {args.to / name}.png")


if __name__ == "__main__":
    main()
