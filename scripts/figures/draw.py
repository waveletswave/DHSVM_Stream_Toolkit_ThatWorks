"""Draw the figures that show a user how Forktail works, from two real cases.

    python scripts/figures/draw.py FOLDER [FIGURE ...] [--to docs/figures]

    overview        the whole way, from a boundary to the check report
    terrain         how the basin and its channels are found,
    ground          what the soil map and the land cover become,
    forcing         and what a cell of the weather brings: part (b) of the
                    overview in three figures
    undrained       why a build stops where water stays on the ground, and
                    what docs/examples/lower_dem.py does about it

The first four show Chiwawa River in Washington and the last one Cane Creek in
North Carolina (cases.py). FOLDER keeps the two cases and what they download,
90 MB. The first run makes it and needs the network. All numbers that a figure
says are taken from the cases while it is drawn. It is shown 900 pixels wide
and saved with twice as many. Needs matplotlib, which the package itself does
not: pip install -e ".[analysis]".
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
from sheet import (ARROW, AXIS, GAP, GIVEN, INK, MARK, POINT, SMALL, SOFT,
                   STEPS, WATER, Map, Sheet, flow_arrow, ramp, shade)

from forktail.dhsvm.directions import dhsvm_targets, stranded
from forktail.standard_case import read_case
from forktail.terrain import read_polygon, terrain_case

sys.path.insert(0, str(ROOT / "docs" / "examples"))
from lower_dem import lowered  # noqa: E402

# What the section `forcing` can take besides AORC. Set these when the package
# has it, and draw `overview` and `forcing` again
NLDAS2 = PRISM = False

WIDTH = 900
# the four columns of the figures of a step: left edges, width, top, and the
# part of Chiwawa's map that is shown
COLUMNS, WIDE, TOP = (12, 236, 460, 684), 204, 92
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
    sources = "AORC (NOAA), hourly, 800 m"
    if NLDAS2:
        sources += ",\nor NLDAS-2 (NASA), hourly, 12 km"
    if PRISM:
        sources += ";\noptional PRISM adjustment of precipitation"
    sheet = Sheet(WIDTH, 709 + GAP * sources.count("\n"))
    sheet.title("Workflow for the Chiwawa River basin, Washington")

    # what a user gives
    x, top = 12, 122
    sheet.panel(x, 80, "a", "Input", NAME)
    sheet.text(x, 103, "`forktail init`")
    ring = np.array(read_polygon(config.basin_polygon, config.crs)[0]
                    .exterior.coords)
    scale = 176 / np.ptp(ring[:, 1])
    sheet.shape(np.c_[x + 2 + (ring[:, 0] - ring[:, 0].min()) * scale,
                      top + (ring[:, 1].max() - ring[:, 1]) * scale],
                "#eceef1", GIVEN, 1.8)
    sheet.text(x + 104, 152, "Basin\nboundary")
    sheet.text(x + 104, 190, "vector\npolygon", color=SOFT)
    sheet.text(x, 338, "Configuration file")
    # the lines are those of the case
    given = yaml.safe_load((folder / "chiwawa/forktail.yaml").read_text())
    lines = []
    for name, keys in (("case", ["name"]), ("basin", ["polygon"]),
                       ("grid", ["crs", "resolution"]), ("period", ["start"])):
        lines += [f"{name}:", *(f"  {key}: {given[name][key]}"
                                for key in keys)]
    lines.append("  ...")
    sheet.box(x, 350, 208, 17 * len(lines) + 15)
    for i, line in enumerate(lines):
        sheet.text(x + 9, 371 + i * 17, f"`{line}`", wide=194)
    sheet.text(x, 563, "All other data are downloaded\n(conterminous US) or "
               "supplied\nby the user", color=SOFT, wide=216)

    # what Forktail makes of it
    x, wide = 252, 402
    sheet.panel(x, 80, "b", "Data retrieval and preprocessing", NAME)
    sheet.text(x, 103, "`forktail build`")
    relief = Relief(case, right=148, tilt=38, width=2 * wide, raise_=1.6)
    y = top
    for name, said, layer, below in (
            ("Meteorological forcing", sources, relief.weather, 96),
            ("Land cover", "Annual NLCD (USGS), 30 m", relief.plants, 96),
            ("Soil texture and depth", "texture: SOLUS100 (USDA), 100 m\n"
             "depth: PNNL formula (slope, elevation)", relief.soil, 96),
            ("Terrain and channel network", "3DEP (USGS), 10 m",
             relief.terrain, 119)):
        sheet.picture(layer(), x, y, wide)
        sheet.text(x + 2, y + below, name)
        sheet.text(x + 2, y + below + 18, said, color=SOFT)
        y += 135 + GAP * said.count("\n")
    end = y + 2

    # the run is the user's
    x, wide = 700, 188
    sheet.panel(x, 80, "c", "Model simulation", NAME)
    sheet.text(x, 103, "Run by the user", color=SOFT)
    for y, name, words, commands in (
            (118, "DHSVM", "input file, maps,\nchannels, forcing",
             "`cd output/dhsvm`\n`DHSVM INPUT`"),
            (250, "EF5/CREST", "control file, maps,\nforcing, parameters",
             "`cd output/ef5`\n`ef5 control.txt`")):
        sheet.box(x, y, wide, 122)
        sheet.text(x + 12, y + 24, name)
        sheet.text(x + 12, y + 43, words, color=SOFT, wide=wide - 20)
        sheet.text(x + 12, y + 88, commands, wide=wide - 20)
    dashed = {"linestyle": (0, (4, 3))}
    sheet.box(x, 382, wide, 32, **dashed)
    sheet.text(x + 12, 403, "Other models (adapter)", color=SOFT,
               wide=wide - 20)

    # what Forktail says of the case and the run
    y = 472
    sheet.panel(x, y, "d", "Verification", NAME)
    sheet.text(x, y + 23, "`forktail report`")
    sheet.box(x, y + 38, wide, 138)
    sheet.text(x + 12, y + 62, "Check report")
    sheet.text(x + 12, y + 84, "basin and outlet\ndrainage to channels\n"
               "forcing time stamps\nwater balance\nstreamflow at outlet",
               color=SOFT, wide=wide - 20)

    # from one to the next
    sheet.arrow((224, 442), (247, 442))
    grey = {"color": ARROW, "lw": 1.5 * POINT}
    sheet.ax.plot([660, 668, 668, 660], [top + 6, top + 6, end, end], **grey,
                  solid_joinstyle="miter")
    sheet.arrow((668, 179), (697, 179))
    sheet.arrow((668, 311), (697, 311))
    sheet.ax.plot([668, 699], [398, 398], **grey | {"lw": 1.1 * POINT},
                  **dashed)
    sheet.arrow((x + wide / 2, 418), (x + wide / 2, 449))
    return sheet


def panels(sheet, names, notes, y):
    """The names of the four columns, and what there is to say of them."""
    for x, letter, name, note in zip(COLUMNS, "abcd", names, notes):
        sheet.panel(x, TOP - 14, letter, name, wide=WIDE + 10)
        sheet.text(x, y, note, color=SOFT, wide=WIDE + 11)


def terrain(folder):
    """From the elevations to the channels."""
    land = Land(built(folder, "chiwawa"))
    case, grid, config = land.case, land.grid, land.config
    area, direction = land.of("drainage_area"), land.of("flow_direction")
    outlet = case.network.outlets.iloc[0]
    overlap = case.checks["basin.outline"].found["overlap"]
    begin = config.routing.channel_area
    sheet = Sheet(WIDTH, 498)
    sheet.title("Terrain and channel network, Chiwawa River basin")
    panels(sheet, (
        "DEM and basin boundary", "D8 flow direction", "Delineated basin",
        "Channel network"), (
        f"3DEP (USGS), 1/3 arc-second\n(about 10 m), averaged to\n"
        f"{grid.dx:g} m. Purple: given boundary",
        f"Detail of (a), {grid.dx:g} m cells.\nBlue: channel cells",
        f"{outlet.drainage_area / 1e6:.0f} km² upstream of the\noutlet. "
        f"Overlap with the given\nboundary: {overlap:.1%}",
        f"Initiation threshold\n{begin / 1e6:g} km²; "
        f"{len(case.network.reaches)} reaches with\nslope, width and bank "
        "height"), LOW + 80)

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
                    (0.01, 0.1, 1, 10, 100), KM2, by=math.log)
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
    sheet = Sheet(WIDTH, 498)
    sheet.title("Soil and vegetation, Chiwawa River basin")
    panels(sheet, (
        "Soil texture", "Soil depth", "Land cover", "Leaf area index"), (
        "SOLUS100 (USDA-NRCS),\n100 m, 0 to 100 cm. Class:\n"
        f"{name.replace('_', ' ')} in {most:.1%} of cells",
        "PNNL formula of slope and\nelevation, with user-defined\nlimits of "
        f"{limits.least:g} and {limits.greatest:g} m",
        f"Annual NLCD (USGS), 30 m,\n{config.vegetation.year}; class at the "
        "cell centre",
        "Uppermost canopy, its height\nin parentheses. Tabulated\nvalues, "
        "not calibrated"), LOW + 80)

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
    for i, name in enumerate(sorted(
            (name for _, name in share("vegetation")[:6]), key=len,
            reverse=True)):
        x, y = COLUMNS[2] + 126 * (i // 3), LOW + 9 + 18 * (i % 3)
        sheet.ax.add_patch(Rectangle((x, y), 11, 10, facecolor=PLANTS[name],
                                     edgecolor=AXIS, linewidth=0.5))
        sheet.text(x + 16, y + 10, name.replace("_", " ").replace(
            "ice snow", "ice and snow"), SMALL, SOFT)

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
    sheet = Sheet(WIDTH, 517)
    sheet.title("Meteorological forcing, Chiwawa River basin")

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
    sheet.panel(COLUMNS[0], TOP - 14, "a", "Forcing grid", wide=WIDE)
    sheet.color_bar(COLUMNS[0], LOW + 10, WIDE, RAIN, low, high,
                    (200, 400, 600, 800), "Precipitation (mm)")
    sheet.text(COLUMNS[0], LOW + 80, "AORC (NOAA), 800 m grid:\n"
               f"{len(total)} cells, each a DHSVM\nstation. Total of October"
               "\nand November 2012", color=SOFT, wide=WIDE + 8)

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
    sheet.panel(COLUMNS[1], TOP - 14, "b", "Hourly forcing at one cell")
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
    sheet.text(COLUMNS[2] + 13 + WIDE / 2, LOW + 54, "Day of October 2012 "
               f"(UTC{zone:+g})".replace("-", "\N{MINUS SIGN}"), SMALL,
               ha="center")
    sheet.text(COLUMNS[1], LOW + 80, "\n".join([
        f"Triangle in (a), elevation {height:,.0f} m. DHSVM input: all six "
        "variables at stations. EF5 input:",
        "grids of precipitation, reference evapotranspiration and, with snow, "
        "air temperature.",
        "Alternatives to AORC: " + "NLDAS-2 (NASA), 12 km; " * NLDAS2
        + "station records; NetCDF grids.",
        *["Optional: hourly precipitation scaled to PRISM monthly totals."]
        * PRISM]), color=SOFT, wide=WIDTH - 8 - COLUMNS[1])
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
    # the largest place: down to where its water stays, and on to the channel
    way = [(233, 210), (234, 209), (235, 208), (236, 207), (236, 206),
           (235, 205), (235, 204)]
    stay, sill = way[2], way[3]
    if place[stay] != 1 or not loop[stay] or not land.channel[sill]:
        sys.exit("the largest place of Cane Creek is not where it was")
    high = f"{z[sill] - z[stay]:.1f} m"
    sheet = Sheet(WIDTH, 508)
    sheet.title("Cells without drainage to a channel, Cane Creek, North "
                "Carolina")

    # where they are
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
    a.scale_bar(0.5)
    low = TOP + a.height
    sheet.ax.add_patch(Rectangle((12, low + 11), 11, 10, facecolor=MARK,
                                 linewidth=0))
    sheet.text(28, low + 21, "undrained", SMALL, SOFT)
    sheet.ax.plot([112, 132], [low + 16] * 2, color=WATER, lw=1.6)
    sheet.text(138, low + 21, "channel", SMALL, SOFT)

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

    channel, opposing = (WATER, 2.0), (MARK, 2.6)
    b.flow(step, lambda *cell: channel if land.channel[cell] else
           opposing if loop[cell] else (ARROW, 1.0))
    for at, look, words in ((x, channel, "channel cell"),
                            (x + 134, opposing, "opposing directions")):
        flow_arrow(sheet.ax, (at, low + 16), (at + 24, low + 16), *look)
        sheet.text(at + 30, low + 21, words, SMALL, SOFT)

    # the way from the side, before and after
    left = x + wide + 26
    before, now = (np.array([height[cell] for cell in way])
                   for height in (z, after))
    floor = 203
    ax = sheet.chart(left + 52, TOP, WIDTH - 64 - left, b.height)
    ax.set_xlim(-0.5, len(way) - 0.5)
    ax.set_ylim(floor, 208)
    ax.set_xticks([])
    ax.set_yticks(range(floor, 209))
    at = np.arange(len(way))
    ax.bar(at, now - floor, 1, floor, color="#d8cfc4", linewidth=0, zorder=2)
    ax.plot(np.repeat(np.arange(len(way) + 1) - 0.5, 2)[1:-1],
            np.repeat(before, 2), color="#5f564d", lw=1.4, zorder=4,
            solid_joinstyle="miter")
    ax.bar(2, before[3] - before[2], 1, before[2], color="#e58d83",
           linewidth=0, zorder=3)
    ax.bar(3, before[3] - now[3], 1, now[3], facecolor="white",
           edgecolor=INK, linewidth=0.9, hatch="/////", zorder=5)
    for i in at[3:]:
        ax.plot([i - 0.5, i + 0.5], [now[i]] * 2, color=WATER, lw=3, zorder=6,
                solid_capstyle="butt")
    for px, py, words, ink, side in (
            (1.62, 205.76, "ponded water", MARK, "left"),
            (2.9, before[3] + 0.1, f"lowered by {fall[sill]:.1f} m", INK,
             "left"),
            (6.45, now[-1] + 0.98, "channel", WATER, "right")):
        ax.text(px, py, words, fontsize=SMALL * POINT, color=ink, ha=side,
                va="bottom")
    sheet.text(left + 14, TOP + b.height / 2, "Elevation (m)", SMALL,
               rotation=90, ha="center", va="center")
    sheet.text(left + 52 + (WIDTH - 64 - left) / 2, low + 21,
               f"Flow path ({grid.dx:g} m cells)", SMALL, ha="center")

    share = first["stranded_share"]
    for px, letter, room, name, note in (
            (12, "a", 218, "Location",
             f"{first['stranded_cells']} of {first['basin_cells']:,} cells "
             f"({share:.1%}) at\n{len(first['places'])} locations. `forktail "
             "build`\nstops and lists them"),
            (x, "b", wide + 12, "Opposing flow directions",
             f"Detail of (a), directions as in DHSVM. The\nadjacent channel "
             f"cell lies {high} higher. Water\nfrom {(place == 1).sum()} "
             "cells stays on the surface.\nDHSVM issues no warning"),
            (left, "c", WIDTH - 8 - left, "DEM correction",
             f"`lower_dem.py` lowers {(fall > 0).sum()} cells by at most\n"
             f"{fall.max():.2f} m. Natural depressions (lakes,\nsinkholes) "
             "should not be corrected")):
        sheet.panel(px, TOP - 14, letter, name)
        sheet.text(px, low + 48, note, color=SOFT, wide=room)
    return sheet


FIGURES = {figure.__name__: figure for figure in (
    overview, terrain, ground, forcing, undrained)}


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
