"""The figures of a report: maps and charts as SVG inside the page.

A map is a picture with one point for each cell, written here as PNG, under
lines and marks. A chart has one axis for its numbers, and every number that it
shows stands in a table of the report too. What lies under the pointer is
named by the browser, from the <title> of a mark, so no script is needed.

Colors: a model has the same one in every figure, and so have a flow to compare
with and the weather. Those of the flows differ for every kind of color vision,
and the names of the lines stand above them.
"""

import base64
import math
import struct
import zlib
from datetime import timedelta

import numpy as np

from casewright.constant_drop import LIMIT
from casewright.report.page import (SQUARE, Html, html, join, number, plain,
                                    share, tag)

INK, SOFT, LINE, LIGHT = "#0b0b0b", "#52514e", "#d9d8d3", "#ecebe7"
SERIES = {"DHSVM": "#257de0", "EF5": "#f47230"}
OTHERS = "#00b894"              # the flow that one of them is set beside
WEATHER = "#64748b"
WATER, MARK = "#1b64be", "#b3261e"
RAMP = ("#cce3fd", "#b6d5f8", "#9dc8f7", "#84b9f3", "#6aabf1", "#519ced",
        "#338ced", "#257de0", "#2370cd", "#1b64be", "#1757ac", "#0f4a96",
        "#0e3d7e")
WIDTH = 780                     # of a figure, in its own units
POINTS = 900                    # at most along one side of a picture
GREYS = 24                      # of a shaded relief
LEAST = 0.0002                  # m3/s, mm or degC along an axis: a flow far
#                               # below that is next to nothing, and its
#                               # numbers have no room beside the axis


# ------------------------------- pictures ------------------------------
def png(index, colors):
    """A picture as PNG: ``index`` has for each cell the number of its color
    in ``colors``, `#rrggbb` or None for a clear one."""
    index = np.asarray(index, dtype=np.uint8)
    rows, cols = index.shape
    palette = b"".join(bytes.fromhex((color or "#ffffff")[1:])
                       for color in colors)
    clear = bytes(0 if color is None else 255 for color in colors)
    lines = np.zeros((rows, cols + 1), dtype=np.uint8)      # 0: no filter
    lines[:, 1:] = index

    def chunk(kind, data):
        return (struct.pack(">I", len(data)) + kind + data
                + struct.pack(">I", zlib.crc32(kind + data)))
    return (b"\x89PNG\r\n\x1a\n"
            + chunk(b"IHDR", struct.pack(">IIBBBBB", cols, rows, 8, 3, 0, 0,
                                         0))
            + chunk(b"PLTE", palette) + chunk(b"tRNS", clear)
            + chunk(b"IDAT", zlib.compress(lines.tobytes(), 9))
            + chunk(b"IEND", b""))


def _image(index, colors, x, y, width, height):
    data = base64.b64encode(png(index, colors)).decode("ascii")
    return tag("image", x=_n(x), y=_n(y), width=_n(width), height=_n(height),
               href=f"data:image/png;base64,{data}",
               preserveAspectRatio="none", style="image-rendering:pixelated")


def _thin(values, most=POINTS):
    """Every so many rows and columns, so that a picture stays small."""
    step = max(1, math.ceil(max(values.shape) / most))
    return values[::step, ::step]


def _shade(elevation, dx, dy):
    """How light the land is with the sun in the north-west, 0 to 1."""
    known = np.isfinite(elevation)
    filled = np.where(known, elevation, np.nanmean(elevation))
    down, right = np.gradient(filled, dy, dx)
    slope = np.arctan(np.hypot(down, right))
    aspect = np.arctan2(down, -right)
    sun, high = math.radians(135), math.radians(45)
    light = math.sin(high) * np.cos(slope) \
        + math.cos(high) * np.sin(slope) * np.cos(sun - aspect)
    return np.where(known, np.clip(light, 0, 1), np.nan)


def _grey(level):
    return "#" + f"{round(255 * level):02x}" * 3


# --------------------------------- maps --------------------------------
class _Map:
    """A grid drawn at a scale, with its lines and marks."""

    def __init__(self, grid, width, left=0.0, top=0.0, most=560):
        self.grid = grid
        self.scale = min(width / grid.cols, most * grid.dx / grid.dy
                         / grid.rows)
        self.width = grid.cols * self.scale
        self.height = grid.rows * self.scale * grid.dy / grid.dx
        self.left, self.top = left, top

    def picture(self, index, colors):
        return _image(_thin(index), colors, self.left, self.top, self.width,
                      self.height)

    def at(self, row, col):
        """Where a place in rows and columns, the first cell at 0.5, is."""
        return (self.left + col * self.scale,
                self.top + row * self.scale * self.grid.dy / self.grid.dx)

    def of(self, x, y):
        """The same for coordinates."""
        col = (x - self.grid.west) / self.grid.dx
        return self.at((self.grid.north - y) / self.grid.dy, col)

    def holds(self, x, y):
        return (self.grid.west <= x <= self.grid.west
                + self.grid.cols * self.grid.dx
                and self.grid.north - self.grid.rows * self.grid.dy <= y
                <= self.grid.north)

    def outline(self, mask):
        """The edge of the cells of ``mask``, as a path."""
        framed = np.pad(np.asarray(mask, dtype=bool), 1)
        parts = []
        # edges between two rows, then between two columns, in runs
        for across, edges in enumerate((framed[1:] != framed[:-1],
                                        (framed[:, 1:]
                                         != framed[:, :-1]).T)):
            for line, row in enumerate(edges):
                ends = np.flatnonzero(np.diff(np.r_[0, row.astype(int), 0]))
                for first, last in ends.reshape(-1, 2):
                    a, b = ((line, first - 1), (line, last - 1))
                    if across:
                        a, b = a[::-1], b[::-1]
                    (x, y), (u, v) = self.at(*a), self.at(*b)
                    parts.append(f"M{_n(x)} {_n(y)}L{_n(u)} {_n(v)}")
        return tag("path", d="".join(parts), fill="none", stroke=INK,
                   stroke_width="1.2", stroke_linecap="square")

    def channels(self, network):
        """Every reach as a line, wider where more land drains through it."""
        cells = network.channel_cells.sort_values(["reach_id", "sequence"])
        own = {reach: part[["row", "col"]].to_numpy() + 0.5
               for reach, part in cells.groupby("reach_id")}
        most, made = network.reaches.drainage_area.max(), []
        for row in network.reaches.itertuples():
            line = own[row.reach_id]
            if row.downstream_id in own:
                line = np.vstack([line, own[row.downstream_id][:1]])
            if len(line) == 1:
                line = np.vstack([line, line])
            where = "L".join(f"{_n(x)} {_n(y)}" for x, y in (
                self.at(*place) for place in line))
            made.append(tag("path", d="M" + where, stroke_width=_n(
                0.7 + 2.3 * math.sqrt(row.drainage_area / most))))
        return tag("g", *made, fill="none", stroke=WATER,
                   stroke_linejoin="round", stroke_linecap="round")

    def scale_bar(self, y):
        """A length that is a round number of km, about a fifth of the
        width."""
        km = self.width / self.scale * self.grid.dx / 1000
        length = _round(km / 5)
        wide = length * 1000 / self.grid.dx * self.scale
        return join(
            tag("path", d=f"M{_n(self.left + 1)} {_n(y - 5)}v4h{_n(wide)}v-4",
                fill="none", stroke=SOFT, stroke_width="1.5"),
            _text(self.left + wide + 9, y, f"{length:g} km, north is up"))


def _round(value):
    """The largest of 1, 2 and 5 times a power of ten that is not above."""
    power = 10.0 ** math.floor(math.log10(value))
    return max(step * power for step in (1, 2, 5) if step * power <= value)


def _mark(kind, x, y, said=None):
    """A sign on a map, with a white ring so that it stands out."""
    ring = dict(stroke="#ffffff", stroke_width="1.6")
    shape = {
        "outlet": dict(name="circle", cx=_n(x), cy=_n(y), r="5.5",
                       fill=MARK),
        "other": dict(name="circle", cx=_n(x), cy=_n(y), r="4", fill=INK),
        "weather": dict(name="path", d=f"M{_n(x)} {_n(y - 6)}l5.5 10h-11z",
                        fill="#f2a600")}[kind]
    return tag(shape.pop("name"), *([tag("title", said)] if said else []),
               **shape, **ring)


def terrain_map(case, stations):
    """The basin in its land, with channels, outlets and the places of the
    weather. ``stations`` are (name, x, y)."""
    grid = case.grid
    inside = case.fields["basin_mask"].values == 1
    drawn = _Map(grid, WIDTH)
    light = _shade(case.fields["elevation"].values.astype(float), grid.dx,
                   grid.dy)
    known = np.isfinite(light)
    level = np.zeros(light.shape, dtype=np.uint8)
    level[known] = np.minimum(light[known] * GREYS, GREYS - 1).astype(int)
    index = np.where(known, level + np.where(inside, 0, GREYS), 2 * GREYS)
    greys = [_grey(0.42 + 0.56 * i / (GREYS - 1)) for i in range(GREYS)]
    pale = [_grey(0.80 + 0.18 * i / (GREYS - 1)) for i in range(GREYS)]
    marks, seen = [], 0
    for name, x, y in stations:
        if drawn.holds(x, y):
            seen += 1
            marks.append(_mark("weather", *drawn.of(x, y), name))
    outlets = case.network.outlets.sort_values("drainage_area")
    for i, row in enumerate(outlets.itertuples(), start=1):
        last = i == len(outlets)
        marks.append(_mark(
            "outlet" if last else "other",
            *drawn.at(row.row + 0.5, row.col + 0.5),
            f"{'the outlet' if last else 'another outlet'}, row {row.row}, "
            f"column {row.col}"))
    foot = drawn.height + 24
    key, at = [], 0
    for kind, words in (("outlet", "outlet"),
                        ("other", "other outlets"),
                        ("weather", "weather"), ("line", "channels"),
                        ("edge", "edge of the basin")):
        if kind == "other" and len(outlets) == 1 or kind == "weather" \
                and not seen:
            continue
        x = 300 + at
        key.append(_mark(kind, x, foot - 4) if kind in (
            "outlet", "other", "weather") else tag(
                "path", d=f"M{x - 8} {_n(foot - 4)}h16", stroke_width="2",
                stroke=WATER if kind == "line" else INK, fill="none"))
        key.append(_text(x + 13, foot, words))
        at += 34 + 7 * len(words)
    return _svg(foot + 8, "Map of the basin", drawn.picture(
        index, [*greys, *pale, None]), drawn.outline(inside),
        drawn.channels(case.network), *marks, drawn.scale_bar(foot), *key)


def class_maps(case, field, names, most=12):
    """A small map for each class of ``field``, the one with the most cells
    first: where it is. ``names`` are those of the classes 1, 2, ..."""
    grid = case.grid
    inside = case.fields["basin_mask"].values == 1
    values = case.fields[field].values
    cells = np.bincount(values[inside], minlength=len(names) + 1)[1:]
    order = [i for i in np.argsort(-cells, kind="stable") if cells[i]][:most]
    across = min(4, max(2, len(order)))
    gap, head = 16, 34
    width = (WIDTH - gap * (across - 1)) / across
    parts, high = [], 0
    for at, i in enumerate(order):
        drawn = _Map(grid, width, most=300)
        high = drawn.height
        drawn.left = (at % across) * (width + gap)
        drawn.top = (at // across) * (high + head + gap) + head
        here = values == i + 1
        parts += [
            _text(drawn.left, drawn.top - 18, names[i], ink=INK),
            _text(drawn.left, drawn.top - 4,
                  f"{share(cells[i] / inside.sum())}% of the basin"),
            drawn.picture(np.where(inside, np.where(here, 1, 0), 2),
                          ["#e4e3df", "#2370cd", None])]
    rows = math.ceil(len(order) / across)
    return _svg(rows * (high + head + gap), "Where each class is", *parts)


def depth_map(case, field, units):
    """A map of a number in every cell, with its scale."""
    inside = case.fields["basin_mask"].values == 1
    values = case.fields[field].values.astype(float)
    low, high = values[inside].min(), values[inside].max()
    drawn = _Map(case.grid, WIDTH * 0.62, most=420)
    level = (values - low) / ((high - low) or 1)
    index = np.where(inside, np.clip(level * len(RAMP), 0, len(RAMP) - 1),
                     len(RAMP)).astype(int)
    left, wide = drawn.width + 40, 16
    step = drawn.height * 0.6 / len(RAMP)
    scale = [tag("rect", x=_n(left), width=wide, height=_n(step + 0.3),
                 y=_n(30 + (len(RAMP) - 1 - i) * step), fill=color)
             for i, color in enumerate(RAMP)]
    foot = 30 + len(RAMP) * step
    return _svg(
        drawn.height + 28, "Map of " + field.replace("_", " "),
        drawn.picture(index, [*RAMP, None]), drawn.outline(inside), *scale,
        _text(left, 18, units, ink=INK),
        _text(left + wide + 8, 40, f"{high:.2f}"),
        _text(left + wide + 8, foot, f"{low:.2f}"),
        drawn.scale_bar(drawn.height + 22))


# -------------------------------- charts -------------------------------
def ticks(low, high, wanted=5):
    """Round numbers from ``low`` to ``high`` or just beyond, over a length
    of LEAST or more."""
    high = low + 1 if high <= low else max(high, low + LEAST)
    raw = (high - low) / wanted
    power = 10.0 ** math.floor(math.log10(raw))
    step = min((s * power for s in (1, 2, 2.5, 5, 10)
                if s * power >= raw * 0.999), default=10 * power)
    first, last = math.floor(low / step + 1e-9), math.ceil(high / step - 1e-9)
    return [round(i * step, 12) for i in range(first, last + 1)]


class _Axes:
    """The plot of a chart with one axis of numbers and one of time."""

    left, right = 56, 8

    def __init__(self, low, high, top, height):
        self.marks = ticks(low, high)
        self.top, self.height = top, height
        self.width = WIDTH - self.left - self.right
        self.low, self.high = self.marks[0], self.marks[-1]

    def y(self, value):
        level = (value - self.low) / (self.high - self.low)
        return self.top + self.height * (1 - level)

    def grid(self):
        step = self.marks[1] - self.marks[0]
        digits = max(0, -math.floor(math.log10(step) + 1e-9))
        if abs(step * 10 ** digits - round(step * 10 ** digits)) > 1e-6:
            digits += 1
        made = []
        for value in self.marks:
            y = self.y(value)
            made += [tag("path", d=f"M{self.left} {_n(y)}h{self.width}",
                         stroke=SOFT if value == 0 else LINE,
                         stroke_width="1"),
                     _text(self.left - 6, y + 4, number(value, digits),
                           anchor="end")]
        return made


def columns(months, values, units, color, about):
    """A column for each month. ``months`` are the first days of them."""
    axes = _Axes(min(0, *values), max(0, *values), top=26, height=180)
    slot = axes.width / len(values)
    wide = min(24, max(slot - 2, slot * 0.7))
    base, made = axes.y(0), []
    for i, (month, value) in enumerate(zip(months, values)):
        x, y = axes.left + slot * i + (slot - wide) / 2, axes.y(value)
        r = min(4, wide / 2, abs(base - y))
        up = 1 if y <= base else -1
        made.append(tag(
            "path", tag("title", f"{month:%B %Y}: {number(value, 1)} "
                        f"{units}"),
            d=f"M{_n(x)} {_n(base)}V{_n(y + up * r)}"
              f"q0 {_n(-up * r)} {_n(r)} {_n(-up * r)}h{_n(wide - 2 * r)}"
              f"q{_n(r)} 0 {_n(r)} {_n(up * r)}V{_n(base)}z", fill=color))
    return _svg(axes.top + axes.height + 40, about, *axes.grid(), *made,
                *_months(axes, months, slot),
                _text(axes.left - 6, 12, units, anchor="end"))


def _months(axes, months, slot):
    """The names of the months under the columns, as many as fit."""
    each = next(n for n in (1, 2, 3, 6, 12) if n * slot >= 30 or n == 12)
    foot, made = axes.top + axes.height, []
    for i, month in enumerate(months):
        middle = axes.left + slot * (i + 0.5)
        if (month.month - 1) % each == 0:
            made.append(_text(middle, foot + 16, f"{month:%b}",
                              anchor="middle"))
        if i == 0 or month.month == 1:
            made.append(_text(middle, foot + 32, f"{month.year}",
                              anchor="middle"))
    return made


def lines(days, series, units, about):
    """Lines over the days of a run. ``series`` are (name, color, values),
    the one behind first; a day that is not known has NaN."""
    top = max(float(np.nanmax(values)) for _, _, values in series)
    axes = _Axes(0, top, top=48, height=230)
    x = axes.left + axes.width * (np.arange(len(days)) + 0.5) / len(days)
    made, key, at = [], [], axes.left
    for name, color, values in series:
        values, path, down = np.asarray(values, dtype=float), [], False
        for place, value in zip(x, values):
            if np.isfinite(value):
                path.append(f"{'L' if down else 'M'}{_n(place)} "
                            f"{_n(axes.y(value))}")
            down = bool(np.isfinite(value))
        made.append(tag("path", tag("title", name), d="".join(path),
                        fill="none", stroke=color, stroke_width="1.8",
                        stroke_linejoin="round"))
        key += [tag("path", d=f"M{at} 12h18", stroke=color, fill="none",
                    stroke_width="3"), _text(at + 24, 16, name, ink=INK)]
        at += 44 + round(7.2 * len(name))
    foot, months = axes.top + axes.height, []
    each = next(n for n in (1, 2, 3, 6, 12)
                if n * 30.4 * axes.width / len(days) >= 34 or n == 12)
    for i, day in enumerate(days):
        if day.day != 1 and i:
            continue
        if day.day == 1 and (day.month - 1) % each == 0:
            place = axes.left + axes.width * i / len(days)
            months += [tag("path", d=f"M{_n(place)} {foot}v5", stroke=SOFT),
                       _text(place, foot + 18, f"{day:%b}",
                             anchor="middle")]
        if i == 0 or (day.month, day.day) == (1, 1):
            place = axes.left + axes.width * i / len(days)
            months.append(_text(place, foot + 34, str(day.year),
                                anchor="middle" if i else "start"))
    return _svg(foot + 42, about, *key, *axes.grid(), *made, *months,
                _text(axes.left - 6, 34, units, anchor="end"))


def daily(series, step):
    """The volume of the days of a flow with steps of this length; NaN where
    a part of the day is missing. A day without any step is not there."""
    groups = series.groupby(series.index.floor("D"))
    return groups.sum().where(groups.count() == timedelta(days=1) // step)


def drops(found):
    """t of the constant drop test by the area at which channels begin, on an
    axis of powers of ten. ``found`` is a constant_drop.Drops. A mark is full
    where the test is passed."""
    own = found.own
    tests = [test for test in found.others if test.area != own.area]
    tests = sorted(tests + [own] * own.enough, key=lambda test: test.area)
    low, high = (math.log10(tests[i].area / 1e6) for i in (0, -1))
    low, high = low - 0.1, high + 0.1
    # t has no end where all streams of a group drop alike
    known = [test for test in tests if math.isfinite(test.t)]
    edge = 1.25 * LIMIT
    axes = _Axes(min([-edge, *(test.t for test in known)]),
                 max([edge, *(test.t for test in known)]), top=50, height=210)
    axes.width -= 44                    # for the names of the two limits

    def at(area):
        return axes.left + axes.width * (
            math.log10(area / 1e6) - low) / (high - low)
    foot = axes.top + axes.height
    dashed = dict(stroke=SOFT, stroke_width="1.5", stroke_dasharray="6 4",
                  fill="none")
    made = [tag("rect", x=axes.left, y=_n(axes.y(LIMIT)), width=axes.width,
                height=_n(axes.y(-LIMIT) - axes.y(LIMIT)), fill=LIGHT),
            *axes.grid()]
    for value in (LIMIT, -LIMIT):
        y = axes.y(value)
        made += [tag("path", d=f"M{axes.left} {_n(y)}h{axes.width}",
                     **dashed),
                 _text(axes.left + axes.width + 5, y + 4,
                       f"t = {number(value)}")]
    if found.least:
        x = at(found.least)
        right = x > axes.left + 0.6 * axes.width
        made += [tag("path", d=f"M{_n(x)} {axes.top}V{foot}", **dashed),
                 _text(x + (-5 if right else 5), axes.top - 6, "suggested: "
                       f"{plain(found.least / 1e6)} {SQUARE} or more",
                       ink=INK, anchor="end" if right else None)]
    made.append(tag("path", d="M" + "L".join(
        f"{_n(at(test.area))} {_n(axes.y(test.t))}" for test in known),
        fill="none", stroke=WATER, stroke_width="1.2"))
    # that of the case last, so that it lies above the others
    for test in sorted(known, key=lambda test: test is own):
        made.append(_dot(
            at(test.area), axes.y(test.t), test.passes, test is own,
            f"{plain(test.area / 1e6)} {SQUARE}: t {number(test.t, 2)}, "
            "{:,} and {:,} streams".format(*test.streams)))
    for power in range(math.floor(low), math.ceil(high) + 1):
        for step in (1, 2, 5):
            area = step * 10.0 ** power
            if low <= math.log10(area) <= high:
                x = at(area * 1e6)
                made += [tag("path", d=f"M{_n(x)} {foot}v5", stroke=SOFT),
                         _text(x, foot + 18, plain(area), anchor="middle")]
    key = [_dot(axes.left + 5, 12, True, False), _text(axes.left + 15, 16,
                                                       "passed", ink=INK),
           _dot(axes.left + 85, 12, False, False), _text(
               axes.left + 95, 16, "not passed", ink=INK)]
    if own in known:
        key += [_dot(axes.left + 189, 12, own.passes, True),
                _text(axes.left + 201, 16, "this case", ink=INK)]
    return _svg(
        foot + 42, "t of the constant drop test by the area at which "
        "channels begin", *key, *made, _text(axes.left - 6, 34, "t",
                                             anchor="end"),
        _text(axes.left + axes.width, foot + 36,
              f"a channel begins where so much drains, {SQUARE}",
              anchor="end"))


def _dot(x, y, full, own, said=None):
    """A round mark, or a square on its tip for the case itself; empty where
    the test is not passed."""
    color = INK if own else WATER
    shape = dict(d=f"M{_n(x)} {_n(y - 7)}l7 7l-7 7l-7 -7z") if own else \
        dict(cx=_n(x), cy=_n(y), r="4.5")
    return tag("path" if own else "circle",
               *([tag("title", said)] if said else []), **shape,
               fill=color if full else "#ffffff", stroke=color,
               stroke_width="2")


# -------------------------------- pieces -------------------------------
def _n(value):
    """A length with one decimal, without a zero there."""
    return f"{value:.1f}".removesuffix(".0")


def _text(x, y, words, ink=SOFT, anchor=None):
    return tag("text", words, x=_n(x), y=_n(y), fill=ink, font_size="12",
               text_anchor=anchor)


def _svg(height, about, *inside):
    return tag("svg", *inside, viewBox=f"0 0 {WIDTH} {_n(height)}",
               role="img", aria_label=about)


def figure(picture, *caption):
    """A figure with what there is to see in it."""
    return tag("figure", Html(picture), tag("figcaption", *map(html,
                                                               caption)))
