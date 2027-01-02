"""Draw the figures that show a user how Forktail works, from two real cases.

    python scripts/figures/draw.py FOLDER [FIGURE ...] [--to docs/figures]
                                   [--pdf]

    overview        the whole way, from a boundary to the check report
    terrain         how the basin and its channels are found,
    ground          what the soil map and the land cover become,
    forcing         and what a cell of the weather brings: part (b) of the
                    overview in three figures
    undrained       why a build stops where water stays on the ground, and
                    what docs/examples/lower_dem.py does about it

The first four show Chiwawa River in Washington and the last one Cane Creek in
North Carolina (cases.py). FOLDER keeps the two cases and what they download,
180 MB. The first run makes it in about a minute and needs the network. What a
figure says of a case, its areas, counts and heights, is read from the case
while the figure is drawn. The names and resolutions of the data are written
here. A figure is shown 900 pixels wide and saved with twice as many, or with
--pdf as a page whose words and lines are sharp at any size. Needs matplotlib,
which the package itself does not (pip install -e ".[analysis]"), and the font
of LaTeX, Latin Modern (the package fonts-lmodern of Debian and Ubuntu).
"""

import argparse
import math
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
from sheet import (ARROW, AXIS, BOLD, GAP, GIVEN, INK, MARK, PAPER, POINT,
                   SMALL, SOFT, STEPS, THEIRS, WATER, Map, Sheet, flow_arrow,
                   ramp, shade)

from forktail.dhsvm.directions import dhsvm_targets, stranded
from forktail.standard_case import read_case
from forktail.terrain import read_polygon, terrain_case

sys.path.insert(0, str(ROOT / "docs" / "examples"))
from lower_dem import lowered  # noqa: E402

# What the section `forcing` can take besides AORC. Set these when the package
# has it, and draw `overview` and `forcing` again
NLDAS2 = PRISM = True

WIDTH = 900
# the upper edge of the frames, and the maps of a figure of one step: the left
# edges of its four columns, their width and their upper edge. PART is what is
# shown of Chiwawa's map
START = 52
COLUMNS, WIDE, TOP = (16, 239, 462, 685), 199, 90
PART = (17, 465, 13, 362)
TALL = WIDE * (PART[1] - PART[0]) / (PART[3] - PART[2])
LOW = TOP + TALL                                # the lower edge of the maps
NAME = 18                                       # size of the overview's names
KM2 = "Drainage area (km²)"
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
        own = self.z[self.inside]
        self.low, self.high = own.min(), own.max()
        self.height = np.clip((np.nan_to_num(self.z) - self.low)
                              / (self.high - self.low), 0, 1)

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
    sources = "AORC (NOAA), hourly, about 800 m"
    if NLDAS2:
        sources += ",\nor NLDAS-2 (NASA), hourly, about 12 km"
    if PRISM:
        sources += ";\noptional PRISM adjustment of precipitation"
    more = GAP * sources.count("\n")
    top, end = START, 682 + more
    sheet = Sheet(WIDTH, end + 10)
    sheet.title("Workflow for the Chiwawa River basin, Washington")

    # what a user gives
    sheet.frame(8, top, 228, end - top, "a", "Input", NAME)
    x = 18
    sheet.command(x, 92, "forktail init")
    ring = np.array(read_polygon(config.basin_polygon, config.crs)[0]
                    .exterior.coords)
    tall = 222 + 0.6 * more
    scale = tall / np.ptp(ring[:, 1])
    sheet.shape(np.c_[x + 2 + (ring[:, 0] - ring[:, 0].min()) * scale,
                      130 + (ring[:, 1].max() - ring[:, 1]) * scale],
                "#eceef1", GIVEN, 1.8)
    at = x + 0.57 * tall
    sheet.text(at, 164, "Basin\nboundary", **BOLD)
    sheet.text(at, 202, "vector\npolygon", color=SOFT)
    y = 164 + tall
    sheet.text(x, y, "Configuration file", **BOLD)
    # the lines are those of the case
    given = yaml.safe_load((folder / "chiwawa/forktail.yaml").read_text())
    lines = []
    for name, keys in (("case", ["name"]), ("basin", ["polygon"]),
                       ("grid", ["crs", "resolution"]), ("period", ["start"])):
        lines += [f"{name}:", *(f"  {key}: {given[name][key]}"
                                for key in keys)]
    lines.append("  ...")
    high = 17 * len(lines) + 15
    sheet.box(x, y + 10, 208, high, facecolor=PAPER)
    for i, line in enumerate(lines):
        sheet.text(x + 9, y + 31 + i * 17, f"`{line}`", wide=194)
    sheet.text(x, y + high + 34, "All other data are\ndownloaded (conterminous"
               "\nUS) or supplied by the user", color=SOFT, wide=208)

    # what Forktail makes of it
    sheet.frame(262, top, 396, end - top, "b",
                "Data retrieval and preprocessing", NAME)
    x, wide = 274, 372
    sheet.command(x, 92, "forktail build")
    relief = Relief(case, right=148, tilt=38, width=2 * wide, raise_=1.6)
    y = 126
    for name, said, layer, below in (
            ("Meteorological forcing", sources, relief.weather, 94),
            ("Land cover", "Annual NLCD (USGS), 30 m", relief.plants, 94),
            ("Soil texture and depth", "texture: SOLUS100 (USDA), 100 m\n"
             "depth: PNNL formula (slope, elevation)", relief.soil, 94),
            ("Terrain and channel network", "3DEP (USGS), about 10 m",
             relief.terrain, 115)):
        sheet.picture(layer(), x, y, wide)
        sheet.text(x + 2, y + below, name, **BOLD)
        sheet.text(x + 2, y + below + 18, said, color=SOFT)
        y += 130 + GAP * said.count("\n")

    # the run is the user's
    x, wide = 694, 188
    y, gap = end - 213, 14 + more / 8
    sheet.frame(x - 10, top, wide + 20, y - 26 - top, "c", "Model simulation",
                NAME)
    sheet.text(x, 104, "Run by the user", color=SOFT)
    at = 114
    high = (y - 70 - at) / 2 - gap
    for name, words, commands in (
            ("DHSVM", "input file, maps,\nchannels, forcing",
             "cd output/dhsvm\nDHSVM INPUT"),
            ("EF5/CREST", "control file, maps,\nforcing, parameters",
             "cd output/ef5\nef5 control.txt")):
        sheet.box(x, at, wide, high)
        sheet.text(x + 10, at + 23, name, **BOLD)
        sheet.text(x + 10, at + 42, words, color=SOFT, wide=wide - 18)
        sheet.command(x + 10, at + high - 52, commands, THEIRS)
        at += high + gap
    sheet.box(x, at, wide, 34, linestyle=(0, (4, 3)))
    sheet.text(x + 10, at + 22, "Other models (adapter)", color=SOFT,
               wide=wide - 18)

    # what Forktail says of the case and the run
    sheet.frame(x - 10, y, wide + 20, end - y, "d", "Verification", NAME)
    sheet.command(x, y + 40, "forktail report")
    sheet.box(x, y + 75, wide, 128)
    sheet.text(x + 10, y + 97, "Check report", **BOLD)
    sheet.text(x + 10, y + 117, "basin and outlet\ndrainage to channels\n"
               "forcing time stamps\nwater balance\nstreamflow at outlet",
               color=SOFT, wide=wide - 18)

    # from one to the next
    for left in (236, 658):
        sheet.arrow((left + 2, 330), (left + 24, 330))
    sheet.arrow((x + wide / 2, y - 24), (x + wide / 2, y - 2))
    return sheet


def columns(title, names, notes):
    """A sheet with a frame for each of the four columns, and under the maps
    what there is to say of them."""
    end = LOW + 91 + GAP * max(note.count("\n") for note in notes)
    sheet = Sheet(WIDTH, end + 10)
    sheet.title(title)
    for x, letter, name, note in zip(COLUMNS, "abcd", names, notes):
        sheet.frame(x - 8, START, WIDE + 16, end - START, letter, name)
        sheet.text(x, LOW + 80, note, color=SOFT, wide=WIDE + 4)
    return sheet


def terrain(folder):
    """From the elevations to the channels."""
    land = Land(built(folder, "chiwawa"))
    case, grid, config = land.case, land.grid, land.config
    area, direction = land.of("drainage_area"), land.of("flow_direction")
    outlet = case.network.outlets.iloc[0]
    overlap = case.checks["basin.outline"].found["overlap"]
    begin = config.routing.channel_area
    sheet = columns("Terrain and channel network, Chiwawa River basin", (
        "DEM and basin boundary", "D8 flow direction", "Delineated basin",
        "Channel network"), (
        f"USGS 3DEP, 1/3 arc-second\n(about 10 m), averaged to\n"
        f"{grid.dx:g} m. Purple: given boundary",
        f"Detail of (a), {grid.dx:g} m cells.\nBlue: channel cells",
        f"{outlet.drainage_area / 1e6:.0f} km² upstream of the\noutlet. "
        f"Overlap with the given\nboundary: {overlap:.1%}",
        f"Initiation threshold\n{begin / 1e6:g} km²; "
        f"{len(case.network.reaches)} reaches with\nslope, width and bank "
        "height"))

    # the elevations, the boundary, and where the next picture lies
    color = LAND(land.height)[..., :3] * land.light
    a = Map(sheet, grid, COLUMNS[0], TOP, WIDE, PART)
    a.image(color)
    ring = np.array(read_polygon(config.basin_polygon, grid.crs)[0]
                    .exterior.coords)
    for over, line, z in (("white", 2.6, 3), (GIVEN, 1.5, 4)):
        a.ax.plot(*a.place(*ring.T), color=over, lw=line, zorder=z)
    window = top, end, left, right = 42, 51, 108, 115
    a.ax.fill([left - 4, right + 3, right + 3, left - 4],
              [top - 4, top - 4, end + 3, end + 3], color="white", zorder=6)
    a.frame(window, 1.1, z=7)
    for over, line in (("white", 2.6), (INK, 0.9)):
        a.ax.plot([right - 0.5, PART[3] + (COLUMNS[1] - COLUMNS[0] - WIDE)
                   / a.scale], [(top + end - 1) / 2] * 2, color=over, lw=line,
                  zorder=5, clip_on=False)
    a.scale_bar(5)
    sheet.color_bar(COLUMNS[0], LOW + 10, WIDE, LAND, land.low, land.high,
                    (1000, 1500, 2000, 2500), "Elevation (m)")

    # the way of the water from cell to cell
    b = Map(sheet, grid, COLUMNS[1], TOP, WIDE, window)
    piece = land.z[top:end, left:right]
    b.image(LAND(np.clip((land.z - piece.min()) / np.ptp(piece), 0, 1) * 0.85
                 + 0.05)[..., :3] * 0.86 + 0.14, smooth=False)

    def look(area):
        return (WATER if area >= begin else ARROW,
                0.9 * (0.8 + 2.6 * np.sqrt(area / 2e6)))
    b.flow(lambda *cell: STEPS[int(direction[cell])],
           lambda *cell: look(area[cell]))
    places = {COLUMNS[1] + WIDE * (i + 0.5) / 4: size
              for i, size in enumerate((0.01, 0.1, 0.5, 1))}
    for at, size in places.items():
        flow_arrow(sheet.ax, (at - 12, LOW + 15), (at + 12, LOW + 15),
                   *look(size * 1e6))
    sheet.scale(COLUMNS[1] + WIDE / 2, LOW + 10, places, KM2)

    # what drains to the outlet, and the channels
    c = Map(sheet, grid, COLUMNS[2], TOP, WIDE, PART)
    cell, most = grid.dx * grid.dy, outlet.drainage_area
    c.image(land.only(AREA(np.nan_to_num(np.clip(
        np.log(area / cell) / np.log(most / cell), 0, 1)))[..., :3]))
    c.edge(land.inside, 0.9)
    sheet.color_bar(COLUMNS[2], LOW + 10, WIDE, AREA, cell / 1e6, most / 1e6,
                    (0.1, 1, 10, 100), KM2, by=math.log)
    d = Map(sheet, grid, COLUMNS[3], TOP, WIDE, PART)
    d.image(land.only(color * 0.72 + 0.28))
    thin, thick = 0.5, 1.9
    d.channels(case, thin, thick)
    d.edge(land.inside, 0.7)
    places = {COLUMNS[3] + WIDE * (i + 0.5) / 4: size
              for i, size in enumerate((1, 10, 100, 400))}
    for at, size in places.items():
        sheet.ax.plot([at - 12, at + 12], [LOW + 15] * 2, color=WATER,
                      lw=thin + thick * math.sqrt(size * 1e6 / most))
    sheet.scale(COLUMNS[3] + WIDE / 2, LOW + 10, places, KM2)
    for map_ in (c, d):
        map_.ax.plot(outlet.col, outlet.row, "o", ms=6.5, mfc=MARK,
                     mec="white", mew=1, zorder=7, clip_on=False)
    c.ax.text(outlet.col - 13, outlet.row + 7, "outlet", color=MARK,
              fontsize=SMALL * POINT, ha="right", va="center", zorder=8)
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
    limits = config.soil.depth.formula
    sheet = columns("Soil and vegetation, Chiwawa River basin", (
        "Soil texture", "Soil depth", "Land cover", "Leaf area index"), (
        "SOLUS100 (USDA-NRCS),\n100 m, mean of the top 1 m.\n"
        f"{name.replace('_', ' ').capitalize()} in {most:.1%} of cells",
        "PNNL formula of slope and\nelevation, with user-defined\nlimits of "
        f"{limits.least:g} and {limits.greatest:g} m",
        f"Annual NLCD (USGS), 30 m,\n{config.vegetation.year}; class at the "
        "cell center",
        "Uppermost canopy, its height\nin parentheses. Tabulated\nvalues, "
        "not calibrated"))

    # the clay, the depth and the vegetation classes
    for x, field, colors, low, high, ticks, words in (
            (COLUMNS[0], "clay", SOIL, 3, 14, (4, 6, 8, 10, 12),
             "Clay content (%)"),
            (COLUMNS[1], "soil_depth", DEPTH, 2, 5, (2, 3, 4, 5),
             "Soil depth (m)")):
        values = np.nan_to_num(land.around(case, case.fields[field].values))
        color = colors(np.clip((values - low) / (high - low), 0, 1))[..., :3]
        map_ = Map(sheet, land.grid, x, TOP, WIDE, PART)
        map_.image(land.only(color * (1 + 0.35 * (land.light - 1))))
        map_.edge(land.inside, 0.7)
        if field == "clay":
            map_.scale_bar(5)
        sheet.color_bar(x, LOW + 10, WIDE, colors, low, high, ticks, words)
    map_ = Map(sheet, land.grid, COLUMNS[2], TOP, WIDE, PART)
    map_.image(land.only(land.around(case, class_colors(case))
                         * (1 + 0.5 * (land.light - 1))))
    map_.edge(land.inside, 0.7)
    # the six largest classes, the long names in the first column
    said = {name.replace("_", " ").replace("ice snow", "ice and snow"): name
            for _, name in share("vegetation")[:6]}
    for i, name in enumerate(sorted(said, key=len, reverse=True)):
        x, y = COLUMNS[2] + 126 * (i // 3), LOW + 9 + 18 * (i % 3)
        sheet.ax.add_patch(Rectangle(
            (x, y), 11, 10, facecolor=PLANTS[said[name]], edgecolor=AXIS,
            linewidth=0.5))
        sheet.text(x + 16, y + 10, name, SMALL, SOFT)

    # what a class brings
    ax = sheet.chart(COLUMNS[3] + 38, TOP, WIDE - 38, TALL + 14)
    ax.set_xlim(1, 12)
    ax.set_ylim(0, 4.6)
    ax.set_xticks([1, 4, 7, 10], ["Jan", "Apr", "Jul", "Oct"])
    ax.get_xticklabels()[0].set_ha("left")
    ax.set_yticks(range(5))
    sheet.text(COLUMNS[3] + 14, TOP + TALL / 2, "Leaf area index (m²/m²)",
               SMALL, rotation=90, ha="center", va="center")
    sheet.text(COLUMNS[3] + 38 + (WIDE - 38) / 2, LOW + 54, "Month", SMALL,
               ha="center")
    kinds = {kind.name: kind for kind in case.vegetation.classes}
    for name, x, y, words, color, ink, side in (
            ("evergreen_forest", 12, 4.13, "evergreen forest ({:g} m)",
             PLANTS["evergreen_forest"], "#2f6a48", "right"),
            ("woody_wetland", 1.3, 2.97, "woody\nwetland\n({:g} m)",
             PLANTS["woody_wetland"], "#23766f", "left"),
            ("shrub", 6.55, 1.13, "shrub\n({:g} m)", "#bda24f", "#8a6d1f",
             "center")):
        values = kinds[name].values[kinds[name].canopy[0]]
        ax.plot(range(1, 13), values["lai"], lw=2, color=color,
                solid_joinstyle="round", clip_on=False, zorder=3)
        for i, line in enumerate(words.format(values["height"]).split("\n")):
            ax.annotate(line, (x, y), (0, -17 * i * POINT), color=ink,
                        ha=side, textcoords="offset points", zorder=2,
                        fontsize=SMALL * POINT, bbox=dict(
                            facecolor="white", pad=0.6, edgecolor="none"))
    return sheet


def forcing(folder):
    """The cells of the weather and what one of them brings."""
    config = built(folder, "chiwawa")
    case, land = read_case(config.output_dir / "standard_case"), Land(config)
    f, grid = case.forcing, land.grid
    to_map = Transformer.from_crs(f.crs, grid.crs, always_xy=True)
    rows, cols = np.nonzero(f.needed)
    total = np.nansum(f.values["precipitation"], axis=0)[rows, cols]
    end = LOW + 91 + GAP * 3
    sheet = Sheet(WIDTH, end + 10)
    sheet.title("Meteorological forcing, Chiwawa River basin")
    left = COLUMNS[1] - 8
    sheet.frame(8, START, WIDE + 16, end - START, "a", "Forcing grid")
    sheet.frame(left, START, WIDTH - 8 - left, end - START, "b",
                "Hourly forcing at one cell")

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
    a.scale_bar(5)
    sheet.color_bar(COLUMNS[0], LOW + 10, WIDE, RAIN, low, high,
                    (200, 400, 600, 800), "Total precipitation (mm)")
    sheet.text(COLUMNS[0], LOW + 80, f"AORC (NOAA): {len(total)} cells of\n"
               "about 800 m, each a DHSVM\nstation. Total of October"
               "\nand November 2012", color=SOFT, wide=WIDE + 4)

    # one of them, in the middle, as DHSVM gets it
    x, y = to_map.transform(f.x[cols], f.y[rows])
    one = np.argmin(np.hypot(x - 664500, y - 5322500))
    row, col = rows[one], cols[one]
    a.ax.plot(*a.place(x[one], y[one]), "^", ms=7.5, mfc="#f2a600", mec=INK,
              mew=0.8, zorder=6)
    text = (config.output_dir / "dhsvm" / "INPUT").read_text()
    number = re.search(rf"Station Name (\d+) = cell_{row}_{col}\n", text)[1]
    height = float(re.search(rf"Elevation {number} = (\S+)", text)[1])
    zone = config.dhsvm.meridian / 15
    first, days = datetime(2012, 10, 10, tzinfo=timezone(
        timedelta(hours=zone))), 8
    begin = int((first - f.start) / f.step)
    hours = np.arange(24 * days + 1) / 24
    for i, (name, words, lowest, highest, step) in enumerate((
            ("air_temperature", "Air temperature (°C)", 0, 16, 8),
            ("relative_humidity", "Relative humidity (%)", 0, 100, 50),
            ("wind_speed", "Wind speed (m/s)", 0, 12, 6),
            ("shortwave", "Shortwave radiation (W/m²)", 0, 600, 300),
            ("longwave", "Longwave radiation (W/m²)", 200, 400, 100),
            ("precipitation", "Precipitation (mm/h)", 0, 8, 4))):
        values = f.values[name][begin:begin + 24 * days, row, col]
        if values.min() < lowest or values.max() > highest:
            sys.exit(f"{name} leaves its chart: {values.min():.3g} to "
                     f"{values.max():.3g}")
        x, y = COLUMNS[1 + i % 3], TOP + 24 + (TALL - 106) * (i // 3)
        sheet.text(x, y - 12, words, SMALL)
        ax = sheet.chart(x + 26, y, WIDE - 33, 96)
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
    sheet.text(COLUMNS[2] + 10 + WIDE / 2, LOW + 54, "Day of October 2012 "
               f"(UTC{zone:+g})".replace("-", "\N{MINUS SIGN}"), SMALL,
               ha="center")
    sheet.text(COLUMNS[1], LOW + 80, "\n".join([
        f"Triangle in (a), elevation {height:,.0f} m. DHSVM input: all six "
        "variables at stations. EF5 input:",
        "grids of precipitation, reference evapotranspiration and, with snow, "
        "air temperature.",
        "Alternatives to AORC: " + "NLDAS-2 (NASA), about 12 km; " * NLDAS2
        + "station records; NetCDF grids.",
        *["Optional: hourly precipitation scaled to PRISM monthly totals."]
        * PRISM]), color=SOFT, wide=WIDTH - 12 - COLUMNS[1])
    return sheet


def undrained(folder):
    """Cells from which DHSVM leads no water to a channel, and what is done
    about them."""
    land = Land(configuration(folder, "cane_creek"), raise_=4)
    grid, z, inside = land.grid, land.z, land.inside
    target = dhsvm_targets(z, inside, grid.dx)
    place, loop = stranded(target, land.channel, inside)
    target = target.reshape(grid.shape)
    _, _, after, first, _, _ = lowered(land.config)
    fall = np.nan_to_num(z - after)
    # the largest place: the way of its water once the DEM is lowered, down to
    # where it stayed before and on along the channel
    later = dhsvm_targets(after, inside, grid.dx).reshape(grid.shape)
    way = [(233, 210)]
    while len(way) < 8:
        way.append(divmod(int(later[way[-1]]), grid.cols))
    stay, sill = way[3], way[4]
    if place[stay] != 1 or not loop[stay] or not land.channel[sill]:
        sys.exit("the largest place of Cane Creek is not where it was")
    high = f"{z[sill] - z[stay]:.1f} m"
    sheet = Sheet(WIDTH, 500)
    sheet.title("Cells without drainage to a channel, Cane Creek, North "
                "Carolina")

    # where they are
    rows, cols = np.nonzero(inside)
    part = rows.min() - 5, rows.max() + 6, cols.min() - 5, cols.max() + 6
    color = land.only(LAND(land.height * 0.8)[..., :3] * land.light * 0.5
                      + 0.5)
    color[place > 0] = to_rgb(MARK)
    a = Map(sheet, grid, 16, TOP, 200, part)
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
    a.scale_bar(0.5)
    low = TOP + a.height
    sheet.ax.add_patch(Rectangle((16, low + 11), 11, 10, facecolor=MARK,
                                 linewidth=0))
    sheet.text(32, low + 21, "undrained", SMALL, SOFT)
    sheet.ax.plot([116, 136], [low + 16] * 2, color=WATER, lw=1.6)
    sheet.text(142, low + 21, "channel", SMALL, SOFT)

    # the largest of these places, cell by cell
    x, wide = 240, 312
    b = Map(sheet, grid, x, TOP, wide, window)
    piece = z[top:end, left:right]
    tint = LAND(np.clip((np.nan_to_num(z) - piece.min()) / np.ptp(piece), 0, 1)
                * 0.8 + 0.05)[..., :3] * 0.7 + 0.3
    tint[place > 0] = tint[place > 0] * 0.35 + 0.65 * np.array(
        [0.97, 0.83, 0.8])
    tint[loop] = to_rgb("#e58d83")
    b.image(tint, smooth=False)
    # the cell that (c) lowers has the same strokes there
    b.ax.add_patch(Rectangle((sill[1] - 0.5, sill[0] - 0.5), 1, 1, fill=False,
                             edgecolor=INK, linewidth=0.9, hatch="/////",
                             zorder=3))

    def step(row, col):
        if inside[row, col]:
            down, over = divmod(target[row, col], grid.cols)
            return down - row, over - col

    channel, opposing = (WATER, 2.0), (MARK, 2.6)
    b.flow(step, lambda *cell: channel if land.channel[cell] else
           opposing if loop[cell] else (ARROW, 1.0))
    for at, look, words in ((x, channel, "channel cell"),
                            (x + 134, opposing, "opposing directions")):
        flow_arrow(sheet.ax, (at, low + 16), (at + 24, low + 16), *look)
        sheet.text(at + 30, low + 21, words, SMALL, SOFT)

    # the way from the side, before and after
    left = x + wide + 24
    before, now = (np.array([height[cell] for cell in way])
                   for height in (z, after))
    floor = 203
    ax = sheet.chart(left + 54, TOP + 4, WIDTH - 70 - left, b.height - 4)
    ax.set_xlim(-0.5, len(way) - 0.5)
    ax.set_ylim(floor, 208)
    ax.set_xticks([])
    ax.set_yticks(range(floor, 209))
    at = np.arange(len(way))
    ax.bar(at, now - floor, 1, floor, color="#d8cfc4", linewidth=0, zorder=2)
    ax.plot(np.repeat(np.arange(len(way) + 1) - 0.5, 2)[1:-1],
            np.repeat(before, 2), color="#5f564d", lw=1.4, zorder=4,
            solid_joinstyle="miter")
    ax.bar(4, before[4] - now[4], 1, now[4], facecolor="white",
           edgecolor=INK, linewidth=0.9, hatch="/////", zorder=5)
    ax.plot([2.5, 3.5], [now[3]] * 2, color=MARK, lw=3, zorder=6,
            solid_capstyle="butt")
    for i in at[4:]:
        ax.plot([i - 0.5, i + 0.5], [now[i]] * 2, color=WATER, lw=3, zorder=6,
                solid_capstyle="butt")
    for px, py, words, ink, side in (
            (3.45, now[3] - 0.45, "water stayed here", MARK, "right"),
            (3.6, before[4] + 0.1, f"lowered by {fall[sill]:.1f} m", INK,
             "left"),
            (7.45, now[-1] + 0.98, "channel", WATER, "right")):
        ax.text(px, py, words, fontsize=SMALL * POINT, color=ink, ha=side,
                va="bottom", zorder=7)
    sheet.text(left + 11, TOP + b.height / 2, "Elevation (m)", SMALL,
               rotation=90, ha="center", va="center")
    sheet.text(left + 54 + (WIDTH - 70 - left) / 2, low + 21,
               f"Flow path after correction ({grid.dx:g} m cells)", SMALL,
               ha="center")

    share = first["stranded_share"]
    for px, letter, room, name, note in (
            (16, "a", 200, "Location",
             f"{first['stranded_cells']} of {first['basin_cells']:,} cells "
             f"({share:.1%}) at\n{len(first['places'])} locations. `forktail "
             "build`\nstops and lists them"),
            (x, "b", wide, "Opposing flow directions",
             f"Detail of (a), directions as in DHSVM. The\nadjacent channel "
             f"cell lies {high} higher. Water\nfrom {(place == 1).sum()} "
             "cells stays on the surface. DHSVM\ndoes not name these cells"),
            (left, "c", WIDTH - 16 - left, "DEM correction",
             f"`lower_dem.py` lowers {(fall > 0).sum()} cells by at most\n"
             f"{fall.max():.2f} m. Natural depressions (lakes,\nsinkholes) "
             "should not be corrected")):
        sheet.frame(px - 8, START, room + 16, 490 - START, letter, name)
        sheet.text(px, low + 48, note, color=SOFT, wide=room + 4)
    return sheet


FIGURES = {figure.__name__: figure for figure in (
    overview, terrain, ground, forcing, undrained)}


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("folder", type=Path)
    parser.add_argument("figure", nargs="*", help=", ".join(FIGURES))
    parser.add_argument("--to", type=Path, default=ROOT / "docs" / "figures")
    parser.add_argument("--pdf", action="store_true", help="write PDF and not "
                        "PNG, for slides and for print")
    args = parser.parse_args()
    for name in args.figure:
        if name not in FIGURES:
            parser.error(f"no figure {name}; there are {', '.join(FIGURES)}")
    args.to.mkdir(parents=True, exist_ok=True)
    for name in args.figure or FIGURES:
        path = args.to / f"{name}{'.pdf' if args.pdf else '.png'}"
        FIGURES[name](args.folder).save(path)
        print(f"wrote {path}")


if __name__ == "__main__":
    main()
