"""What the figures are made of: a sheet whose unit is a pixel at the width at
which it is shown, counted from the upper left corner, and the maps and charts
that stand on it."""

import math
import re
from pathlib import Path
from xml.etree import ElementTree

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib import font_manager  # noqa: E402
from matplotlib.collections import LineCollection  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402
from matplotlib.patches import (FancyArrowPatch, PathPatch,  # noqa: E402
                                Polygon, Rectangle)
from matplotlib.path import Path as Line  # noqa: E402
from matplotlib.patheffects import withStroke  # noqa: E402
from matplotlib.text import Text  # noqa: E402
from PIL import Image  # noqa: E402

INK, SOFT = "#1f2328", "#4b535d"
AXIS, GRID, ARROW = "#8c959f", "#e6e8eb", "#3c4043"
LINE, STRIP, PAPER = "#aab2bc", "#e9ecf1", "#f7f8fa"
GIVEN, WATER, MARK = "#5b3fc8", "#1b64be", "#b3261e"
# the commands of Forktail and those of a model: ground, line and letters
OURS, THEIRS = ("#f1edfb", "#ab9be6", "#3f2b92"), ("#f1f3f5", LINE, INK)
HEAD, TEXT, CODE, SMALL = 20, 16, 14.5, 14.5    # size of letters, pixels
GAP = 19                                        # from one line to the next
HIGH = 30                                       # the strip on top of a frame
POINT = 0.72                                    # points in a pixel
BOLD = {"weight": 700}
BIRD = Path(__file__).resolve().parents[2] / "docs/figures/black_bird.svg"
# the steps of ESRI's flow directions, rows and columns
STEPS = {1: (0, 1), 2: (1, 1), 4: (1, 0), 8: (1, -1), 16: (0, -1),
         32: (-1, -1), 64: (-1, 0), 128: (-1, 1)}


def needed(*names):
    """Stop where this computer lacks one of these fonts. The list of fonts
    that matplotlib keeps can be older than a font, so the files are looked
    through before it stops."""
    fonts = font_manager.fontManager

    def missing():
        return set(names) - {font.name for font in fonts.ttflist}
    if missing():
        for path in font_manager.findSystemFonts():
            if Path(path).name.startswith("lm"):
                fonts.addfont(path)
    if missing():
        raise SystemExit(
            f"The figures need the font {' and '.join(sorted(missing()))}. It "
            "is free: the package fonts-lmodern of Debian and Ubuntu, or\n"
            "https://www.gust.org.pl/projects/e-foundry/latin-modern")
    return names


# Latin Modern is the typeface of LaTeX, Computer Modern, with more letters and
# signs, and this is its sans serif. With another font the lines have other
# lengths
SANS, MONO = needed("LM Sans 10", "LM Mono Light 10")
# It was cut for ink, which spreads, and looks thin on a screen. So every
# letter that is not bold gets a line around it, this wide in pixels
STROKE = 0.2


def ramp(*colors):
    return LinearSegmentedColormap.from_list("ramp", colors, N=512)


class Sheet:
    """A white sheet, saved with ``times`` as many pixels as it is shown."""

    def __init__(self, width, height, times=2):
        self.width, self.height, self.times = width, height, times
        plt.rcParams.update({"font.family": SANS,
                             "axes.unicode_minus": False})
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

    def text(self, x, y, words, size=TEXT, color=INK, wide=None, **more):
        """Words from a baseline at ``y``, every further line GAP below. What
        stands between two signs ` is code. Stops where a line is longer than
        ``wide``. Gives back the length of the last one."""
        code = {"family": MONO, "fontsize": CODE * POINT, **BOLD}
        for i, line in enumerate(words.split("\n")):
            length = 0
            for j, part in enumerate(line.split("`")):
                look = {"fontsize": size * POINT} | more | (
                    code if j % 2 else {})
                made = self.ax.text(x + length, y + i * GAP, part,
                                    color=color, **look)
                length += made.get_window_extent(
                    self.fig.canvas.get_renderer()).width / self.times
            if wide and length > wide:
                raise SystemExit(f"{line!r} is {length:.0f} pixels long, and "
                                 f"there is room for {wide:.0f}")
        return length

    def box(self, x, y, width, height, **more):
        self.ax.add_patch(Rectangle(
            (x, y), width, height, **{
                "facecolor": "white", "edgecolor": AXIS, "zorder": 1,
                "linewidth": 1.1 * POINT} | more))

    def frame(self, x, y, width, height, letter, words, size=TEXT):
        """A part of the figure in its frame, with its name after its letter
        in a strip at the top."""
        self.box(x, y, width, height, zorder=0, edgecolor=LINE)
        self.box(x, y, width, HIGH, zorder=0, edgecolor=LINE, facecolor=STRIP)
        base = y + HIGH / 2 + size * 0.35
        space = 9 + self.text(x + 9, base, f"({letter})", size, **BOLD) + 6
        self.text(x + space, base, words, size, wide=width - 6 - space)

    def command(self, x, y, words, look=OURS):
        """Commands as they are typed, in a box whose upper left corner is
        given. Gives back its lower edge."""
        ground, line, ink = look
        lines = words.split("\n")
        long = max(self.text(x + 8, y + 17 + 17 * i, f"`{line_}`", color=ink)
                   for i, line_ in enumerate(lines))
        high = 17 * len(lines) + 8
        self.box(x, y, long + 16, high, facecolor=ground, edgecolor=line)
        return y + high

    def title(self, words, width=36):
        """What the figure shows, and in the other corner the name of the
        package with its bird."""
        self.text(12, 34, words, HEAD, **BOLD)
        drawing = ElementTree.parse(BIRD).getroot()
        scale = width / float(drawing.get("viewBox").split()[2])
        x, y = self.width - 8 - width, 8.4
        codes = {"M": Line.MOVETO, "L": Line.LINETO, "C": Line.CURVE4}
        for part in drawing.iter("{http://www.w3.org/2000/svg}path"):
            points, kinds = [], []
            for kind, numbers in re.findall(r"([MLCZ])([^MLCZ]*)",
                                            part.get("d")):
                if kind == "Z":
                    points.append(points[-1])
                    kinds.append(Line.CLOSEPOLY)
                    continue
                pairs = np.array(numbers.split(), float).reshape(-1, 2)
                points += list(pairs * scale + (x, y))
                kinds += [codes[kind]] * len(pairs)
            self.ax.add_patch(PathPatch(Line(points, kinds), linewidth=0,
                                        facecolor=part.get("fill"), zorder=3))
        self.text(x - 4, 34, "Forktail", HEAD, ha="right", **BOLD)

    def arrow(self, a, b):
        self.ax.add_patch(FancyArrowPatch(
            a, b, arrowstyle="-|>,head_length=0.6,head_width=0.34",
            mutation_scale=14, linewidth=2.2 * POINT, color=ARROW, shrinkA=0,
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

    def scale(self, x, y, numbers, words):
        """The numbers of a scale that stands at ``y``, each below its place,
        and under them what they are."""
        for at, number in numbers.items():
            self.text(at, y + 25, f"{number:,g}", SMALL, SOFT, ha="center")
        self.text(x, y + 44, words, SMALL, ha="center")

    def color_bar(self, x, y, width, colors, low, high, ticks, words,
                  by=float):
        """A scale of colors from ``low`` to ``high``; ``by=math.log`` has its
        steps grow."""
        self.ax.imshow(colors(np.linspace(0, 1, 400))[None, :, :3],
                       extent=(x, x + width, y + 9, y), aspect="auto",
                       zorder=3)
        self.limits()
        places = {x + (by(tick) - by(low)) / (by(high) - by(low)) * width: tick
                  for tick in ticks}
        for at in places:
            self.ax.plot([at, at], [y + 9, y + 12.5], color=SOFT, lw=0.8)
        self.scale(x + width / 2, y, places, words)

    def save(self, path):
        """Write a PNG, without the transparency that matplotlib adds to it:
        nothing of a sheet is transparent, and the file is a tenth smaller. Or
        a PDF, whose words and lines stay sharp however large they are shown,
        with the maps as they are in the PNG."""
        self.fig.canvas.draw()          # now every number of an axis is there
        for words in self.fig.findobj(Text):
            if words.get_weight() != BOLD["weight"] and \
                    not words.get_path_effects():
                words.set_path_effects([withStroke(
                    linewidth=STROKE * POINT, foreground=words.get_color())])
        if path.suffix == ".pdf":
            self.fig.savefig(path, metadata={"CreationDate": None})
        else:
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

    def scale_bar(self, km):
        """How long some km are, in the lower left corner of the map."""
        wide, pixel = km * 1000 / self.grid.dx, 1 / self.scale
        x = self.part[2] - 0.5 + 8 * pixel
        y = self.part[1] - 0.5 - 8 * pixel
        halo = [withStroke(linewidth=3.5 * POINT, foreground="white")]
        self.ax.plot([x, x, x + wide, x + wide],
                     [y - 4 * pixel, y, y, y - 4 * pixel], color=INK, lw=1.1,
                     solid_joinstyle="miter", zorder=8, path_effects=halo)
        self.ax.text(x + wide + 6 * pixel, y + 1 * pixel, f"{km} km",
                     fontsize=SMALL * POINT, color=INK, zorder=8,
                     path_effects=halo)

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
                flow_arrow(self.ax, (col - over * 0.38, row - down * 0.38),
                           (col + over * 0.42, row + down * 0.42),
                           *look(row, col))
        self.frame(self.part, 1.2)


def flow_arrow(ax, a, b, color, line):
    """An arrow from ``a`` to ``b`` whose head grows with its line."""
    ax.annotate("", b, a, arrowprops=dict(
        arrowstyle="-|>,head_length=0.42,head_width=0.22", color=color,
        lw=line, shrinkA=0, shrinkB=0, mutation_scale=7 + 3 * line))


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
