"""What the figures are made of: a sheet whose unit is a pixel at the width at
which it is shown, counted from the upper left corner, and the maps and charts
that stand on it."""

import math

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib import font_manager  # noqa: E402
from matplotlib.collections import LineCollection  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402
from matplotlib.patches import (FancyArrowPatch, FancyBboxPatch,  # noqa: E402
                                Polygon)
from PIL import Image  # noqa: E402

INK, SOFT, LINE, PAPER = "#1f2328", "#57606a", "#d0d7de", "#f6f8fa"
AXIS, GRID, ARROW = "#8c959f", "#e6e8eb", "#3c4043"
OURS, OURS_LIGHT, OURS_DARK = "#5b3fc8", "#f0ecfb", "#45309b"
WATER, MARK = "#1b64be", "#b3261e"
HEAD, TEXT, CODE, SMALL = 16.5, 13.2, 12.4, 12  # size of letters, pixels
POINT = 0.72                                    # points in a pixel
# the steps of ESRI's flow directions, rows and columns
STEPS = {1: (0, 1), 2: (1, 1), 4: (1, 0), 8: (1, -1), 16: (0, -1),
         32: (-1, -1), 64: (-1, 0), 128: (-1, 1)}


def known(*names):
    """The first of some fonts that this computer has. The figures of the
    pages were drawn with the first; with others the words are as long as
    those fonts make them."""
    have = {font.name for font in font_manager.fontManager.ttflist}
    return next(name for name in names if name in have)


SANS = known("Inter", "Helvetica Neue", "Arial", "DejaVu Sans")
MONO = known("JetBrains Mono", "Menlo", "Consolas", "DejaVu Sans Mono")


def ramp(*colors):
    return LinearSegmentedColormap.from_list("ramp", colors, N=512)


class Sheet:
    """A white sheet, saved with ``times`` as many pixels as it is shown."""

    def __init__(self, width, height, times=2):
        self.width, self.height, self.times = width, height, times
        plt.rcParams.update({"font.family": SANS, "axes.unicode_minus": False})
        self.fig = plt.figure(figsize=(width / 100, height / 100),
                              dpi=100 * times, facecolor="white")
        self.ax = self.fig.add_axes([0, 0, 1, 1])
        self.ax.axis("off")
        self.limits()

    def limits(self):
        """A picture changes the limits of the axes that it is put on."""
        self.ax.set_xlim(0, self.width)
        self.ax.set_ylim(self.height, 0)

    def axes(self, x, y, width, height):
        """Axes of their own in a part of the sheet."""
        return self.fig.add_axes([
            x / self.width, 1 - (y + height) / self.height,
            width / self.width, height / self.height])

    def text(self, x, y, words, size=TEXT, color=INK, weight=400, mono=False,
             ha="left", va="baseline", gap=18, **more):
        """Words from a baseline at ``y``, every further line ``gap`` below;
        with ``va="middle"`` one line with the middle of its letters there."""
        if va == "middle":
            y += size * (0.365 if mono else 0.363)
        for i, line in enumerate(words.split("\n")):
            made = self.ax.text(
                x, y + i * gap, line, fontsize=size * POINT, color=color,
                weight=weight, family=MONO if mono else SANS, ha=ha,
                va="baseline", **more)
        return made

    def box(self, x, y, width, height, face="white", edge=LINE, line=1.0,
            radius=6, z=1, **more):
        self.ax.add_patch(FancyBboxPatch(
            (x + radius, y + radius), width - 2 * radius, height - 2 * radius,
            boxstyle=f"round,pad={radius},rounding_size={radius}",
            facecolor=face, edgecolor=edge, linewidth=line * POINT, zorder=z,
            **more))

    def command(self, x, y, words, ours=True):
        """A command as it is typed; ``y`` is the middle of its box."""
        made = self.text(x + 9, y, words, CODE, OURS_DARK if ours else INK,
                         500, mono=True, va="middle", zorder=3)
        wide = made.get_window_extent(self.fig.canvas.get_renderer()).width
        self.box(x, y - 12.5, wide / self.times + 18, 25,
                 OURS_LIGHT if ours else "#eceff2", "none", 0, 5, z=2)

    def head(self, x, y, number, words):
        """A heading with the number of the step in the overview."""
        self.ax.add_patch(plt.Circle((x + 11, y - 5.6), 11, color=OURS,
                                     linewidth=0, zorder=2))
        self.text(x + 11, y - 5.6, str(number), TEXT, "white", 700,
                  ha="center", va="middle", zorder=3)
        self.text(x + 30, y, words, HEAD, INK, 600)

    def arrow(self, a, b):
        self.ax.add_patch(FancyArrowPatch(
            a, b, arrowstyle="-|>,head_length=0.62,head_width=0.36",
            mutation_scale=11, linewidth=2.2 * POINT, color=OURS, shrinkA=0,
            shrinkB=0, zorder=4, joinstyle="miter", capstyle="butt"))

    def picture(self, rgba, x, y, width):
        height = width * rgba.shape[0] / rgba.shape[1]
        self.ax.imshow(rgba, extent=(x, x + width, y + height, y), zorder=2,
                       interpolation="lanczos", aspect="auto")
        self.limits()

    def shape(self, points, face, edge, line=1.6):
        self.ax.add_patch(Polygon(
            points, closed=True, facecolor=face, edgecolor=edge,
            linewidth=line * POINT, joinstyle="round", zorder=3))

    def chart(self, x, y, width, height):
        """Axes for a chart: a line below it, and pale lines across."""
        ax = self.axes(x, y, width, height)
        for side in ("top", "right", "left"):
            ax.spines[side].set_visible(False)
        ax.spines["bottom"].set_color(AXIS)
        ax.spines["bottom"].set_linewidth(0.8)
        ax.tick_params(axis="x", length=3, width=0.8, color=AXIS, pad=3,
                       labelsize=SMALL * POINT, labelcolor=SOFT)
        ax.tick_params(axis="y", length=0, pad=4, labelsize=SMALL * POINT,
                       labelcolor=SOFT)
        ax.grid(axis="y", color=GRID, lw=0.8)
        ax.set_axisbelow(True)
        return ax

    def scale_bar(self, map_, x, y, km):
        wide = km * 1000 / map_.grid.dx * map_.scale
        self.ax.plot([x, x, x + wide, x + wide], [y - 4, y, y, y - 4],
                     color=INK, lw=1.1, solid_joinstyle="miter", zorder=6)
        self.text(x + wide + 6, y + 1, f"{km} km", SMALL, SOFT)

    def color_bar(self, x, y, width, colors, low, high, ticks, words):
        """A scale of colors from ``low`` to ``high``, its numbers below."""
        self.ax.imshow(colors(np.linspace(0, 1, 400))[None, :, :3],
                       extent=(x, x + width, y + 9, y), aspect="auto",
                       zorder=3)
        self.limits()
        for tick in ticks:
            at = x + (tick - low) / (high - low) * width
            self.ax.plot([at, at], [y + 9, y + 12.5], color=SOFT, lw=0.8)
            self.text(at, y + 24, f"{tick:g}", SMALL, SOFT, ha="center")
        self.text(x + width + 10, y + 9.5, words, SMALL, SOFT)

    def save(self, path):
        """Write a PNG, without the transparency that matplotlib adds to it:
        nothing of a sheet is transparent, and the file is a tenth smaller."""
        self.fig.canvas.draw()
        Image.fromarray(np.asarray(self.fig.canvas.buffer_rgba())[..., :3]
                        ).save(path, optimize=True)
        plt.close(self.fig)


class Map:
    """A part of a grid on a sheet, (first row, end, first column, end). The
    unit of its axes ``ax`` is a cell, and whole numbers are the middles."""

    def __init__(self, sheet, grid, x, y, width, part):
        self.grid, self.part = grid, part
        top, end, left, right = part
        self.scale = width / (right - left)
        self.height = (end - top) * self.scale * grid.dy / grid.dx
        self.ax = sheet.axes(x, y, width, self.height)
        self.ax.axis("off")
        self.limits()

    def limits(self):
        top, end, left, right = self.part
        self.ax.set_xlim(left - 0.5, right - 0.5)
        self.ax.set_ylim(end - 0.5, top - 0.5)

    def image(self, rgb, smooth=True):
        """The colors of every cell of the grid."""
        self.ax.imshow(
            np.clip(rgb, 0, 1), interpolation="antialiased" if smooth else
            "nearest", aspect="auto", extent=(
                -0.5, self.grid.cols - 0.5, self.grid.rows - 0.5, -0.5))
        self.limits()

    def place(self, x, y):
        """A place of the coordinate system as column and row."""
        return ((x - self.grid.west) / self.grid.dx - 0.5,
                (self.grid.north - y) / self.grid.dy - 0.5)

    def frame(self, part, line, z=6):
        """A line around a part of the grid."""
        top, end, left, right = (n - 0.5 for n in part)
        self.ax.plot([left, right, right, left, left],
                     [top, top, end, end, top], color=INK, lw=line, zorder=z,
                     solid_joinstyle="miter", clip_on=False)

    def edge(self, mask, line):
        """The border of the cells of ``mask``, along their sides."""
        full = np.pad(mask, 1)
        r, c = np.nonzero(full[1:] != full[:-1])
        flat = np.stack([np.c_[c - 1.5, r - 0.5], np.c_[c - 0.5, r - 0.5]], 1)
        r, c = np.nonzero(full[:, 1:] != full[:, :-1])
        tall = np.stack([np.c_[c - 0.5, r - 1.5], np.c_[c - 0.5, r - 0.5]], 1)
        self.ax.add_collection(LineCollection(
            np.concatenate([flat, tall]), capstyle="round", colors=INK,
            linewidths=line, zorder=3))

    def channels(self, case, thin, thick):
        """The reaches, the wider the more land drains to them."""
        lines = reach_lines(case)
        self.ax.add_collection(LineCollection(
            [np.c_[c, r] for r, c, _ in lines], colors=WATER,
            linewidths=[thin + thick * math.sqrt(a) for *_, a in lines],
            capstyle="round", joinstyle="round", zorder=4))

    def flow(self, step, look):
        """The cells of the part one by one, with an arrow from each to the
        next: ``step(row, col)`` has the rows and columns to it, or None, and
        ``look(row, col)`` the color and the width of the arrow."""
        top, end, left, right = self.part
        for row in range(top, end + 1):
            self.ax.axhline(row - 0.5, color="white", lw=0.8)
        for col in range(left, right + 1):
            self.ax.axvline(col - 0.5, color="white", lw=0.8)
        for row in range(top, end):
            for col in range(left, right):
                if step(row, col) is None:
                    continue
                down, over = step(row, col)
                color, line = look(row, col)
                self.ax.annotate(
                    "", (col + over * 0.42, row + down * 0.42),
                    (col - over * 0.38, row - down * 0.38), arrowprops=dict(
                        arrowstyle="-|>,head_length=0.42,head_width=0.22",
                        color=color, lw=line, shrinkA=0, shrinkB=0,
                        mutation_scale=7 + 3 * line))
        self.frame(self.part, 1.6)


def reach_lines(case):
    """(rows, columns, share of the whole drainage area) of every reach."""
    cells = case.network.channel_cells.sort_values(["reach_id", "sequence"])
    own = {reach: part[["row", "col"]].to_numpy(float)
           for reach, part in cells.groupby("reach_id")}
    most = case.network.reaches.drainage_area.max()
    made = []
    for row in case.network.reaches.itertuples():
        line = own[row.reach_id]
        if row.downstream_id in own:
            line = np.vstack([line, own[row.downstream_id][:1]])
        if len(line) == 1:
            line = np.vstack([line, line])
        made.append((line[:, 0], line[:, 1], row.drainage_area / most))
    return made


def shade(z, grid, raise_=1.5, strength=0.9, high=45):
    """How light the land is, 1 where it is flat, with the sun in the
    north-west and heights ``raise_`` times as large."""
    down, right = np.gradient(z * raise_, grid.dy, grid.dx)
    a = math.radians(high)
    sun = np.array([-math.cos(a) * 0.7071, math.cos(a) * 0.7071,
                    math.sin(a)])
    s = (-right * sun[0] + down * sun[1] + sun[2]) / np.sqrt(
        1 + right**2 + down**2)
    return (1 + strength * (s / sun[2] - 1))[..., None]
