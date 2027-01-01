"""The layers of a case as reliefs: each is cut out along the divide and seen
from the side, so that they lie over one another on the same land."""

import math

import numpy as np
from matplotlib.colors import to_rgb
from PIL import Image, ImageDraw
from pyproj import Transformer
from scipy.ndimage import map_coordinates
from sheet import WATER, ramp, reach_lines

LAND = ramp("#6b9877", "#9fb984", "#d9cb9c", "#c6a780", "#a69284", "#efece8")
SOIL = ramp("#f4e8d5", "#deba8f", "#b27c52", "#6b3f26")
RAIN = ramp("#dcebfa", "#9cc3ec", "#4b8ad6", "#173f86")
PLANTS = {
    "evergreen_forest": "#3f7d57", "mixed_forest": "#6ca05f",
    "deciduous_forest": "#8fb968", "shrub": "#cdb872",
    "grassland": "#e3e193", "pasture": "#ece5a0", "crops": "#dca84b",
    "woody_wetland": "#3fa39c", "herbaceous_wetland": "#8fcfc8",
    "barren": "#b9b0a6", "ice_snow": "#f2f7fc", "open_water": "#5b93d1",
    "developed_open": "#d9a3a0", "developed_low": "#cc7f7b",
    "developed_medium": "#b95b57", "developed_high": "#973d3b"}


class Relief:
    """The basin of a case seen with one direction of the map to the right.

    ``right`` is that direction, degrees clockwise from north, ``tilt`` how
    high the eye stands, degrees above the horizon, ``width`` the width of a
    layer in pixels and ``raise_`` how many times as large heights are. A
    layer is drawn ``finer`` times as large and then brought to its size.
    """

    def __init__(self, case, right, tilt, width, raise_, finer=3):
        self.case, self.grid, self.raise_ = case, case.grid, raise_
        self.finer, self.width = finer, width * finer
        self.inside = case.fields["basin_mask"].values == 1
        z = case.fields["elevation"].values.astype(float)
        self.z = np.where(np.isfinite(z), z, np.nanmean(z))
        turn, tilt = np.radians(right), np.radians(tilt)
        self.sin, self.cos = np.sin(tilt), np.cos(tilt)
        # east and north of a step to the right, and of one away from the eye
        self.across = np.array([np.sin(turn), np.cos(turn)])
        self.away = np.array([-np.cos(turn), np.sin(turn)])
        x, y = self.grid.centres(*np.nonzero(self.inside))
        u, v = (x * way[0] + y * way[1] for way in (self.across, self.away))
        rim = 0.004 * np.ptp(u) + self.grid.dx
        self.u0, self.v0 = u.min() - rim, v.min() - rim
        self.size = (np.ptp(u) + 2 * rim) / self.width      # m a pixel
        self.deep = int(np.ceil((np.ptp(v) + 2 * rim) / self.size))
        uu, vv = np.meshgrid(
            self.u0 + (np.arange(self.width) + 0.5) * self.size,
            self.v0 + (np.arange(self.deep) + 0.5) * self.size)
        east = uu * self.across[0] + vv * self.away[0]
        north = uu * self.across[1] + vv * self.away[1]
        self.row = (self.grid.north - north) / self.grid.dy - 0.5
        self.col = (east - self.grid.west) / self.grid.dx - 0.5
        self.mask = self.smooth(self.inside.astype(float), "constant") > 0.5
        self.high = self.smooth(self.z)
        self.low = self.z[self.inside].min()

    def smooth(self, values, mode="nearest"):
        """``values`` of the grid at every place that is seen."""
        return map_coordinates(values, [self.row, self.col], order=1,
                               mode=mode)

    def light(self, strength):
        """How light the land is, 1 on flat ground, with the sun on the
        left."""
        dv, du = np.gradient(self.high * self.raise_ * 0.55, self.size)
        sun = np.array([-0.62, 0.25, 0.74])
        sun = sun / np.linalg.norm(sun)
        s = (-du * sun[0] - dv * sun[1] + sun[2]) / np.sqrt(
            1 + du**2 + dv**2)
        return (1 + strength * (s / sun[2] - 1))[..., None]

    def lines(self, lines):
        """0 to 1 where one of ``lines`` runs, (rows, columns, width)."""
        paper = Image.new("L", (self.width, self.deep), 0)
        pen = ImageDraw.Draw(paper)
        for row, col, wide in lines:
            x = self.grid.west + (col + 0.5) * self.grid.dx
            y = self.grid.north - (row + 0.5) * self.grid.dy
            u = (x * self.across[0] + y * self.across[1] - self.u0)
            v = (x * self.away[0] + y * self.away[1] - self.v0)
            points = list(zip((u / self.size).tolist(),
                              (v / self.size).tolist()))
            pen.line(points, fill=255, width=max(1, int(round(wide))),
                     joint="curve")
            r = wide / 2
            for px, py in points:
                pen.ellipse([px - r, py - r, px + r, py + r], fill=255)
        return np.asarray(paper, dtype=float)[..., None] / 255

    def draw(self, color, side, thick=0, base=0, flat=False):
        """The layer as RGBA. ``color`` is that of every place that is seen,
        ``side`` that of the edge, which is ``thick`` pixels high, or with
        ``base`` reaches down to a level that many pixels below the lowest
        place, as a block of land does. A ``flat`` layer has no heights."""
        thick, base = thick * self.finer, base * self.finer
        where = np.arange(self.deep)[:, None] * self.sin + (
            0 if flat else (self.high - self.low) * self.raise_ * self.cos
            / self.size) * np.ones_like(self.high)
        top = int(np.ceil(where[self.mask].max())) + 2
        out = np.zeros((top + int(max(thick, base)) + 6, self.width, 4),
                       dtype=np.float32)
        for v in range(self.deep - 1, -1, -1):      # from the back
            c = np.nonzero(self.mask[v])[0]
            y = np.ceil(top - where[v, c]).astype(int)
            for i in range(5):
                out[y + i, c, :3] = color[v, c]
                out[y + i, c, 3] = 1
            front = ~self.mask[v - 1, c] if v else np.ones(len(c), bool)
            c, y = c[front], y[front]
            end = (np.full(len(c), int(top + base - v * self.sin))
                   if base else y + int(thick))
            for column, first, last in zip(c, y + 2, end):
                out[first:last, column, :3] = to_rgb(side)
                out[first:last, column, 3] = 1
        return smaller(np.clip(out, 0, 1), self.finer)

    def terrain(self):
        """The elevations as a block of land, with the channels on it."""
        z = (self.high - self.low) / np.ptp(self.z[self.inside])
        wide = 0.62 * self.finer * 2
        water = self.lines([(r, c, wide * (0.55 + 3.0 * math.sqrt(a)))
                            for r, c, a in reach_lines(self.case)])
        color = LAND(np.clip(z, 0, 1))[..., :3] * self.light(0.95)
        return self.draw(color * (1 - water) + np.array(to_rgb(WATER))
                         * water, "#8b776a", base=10)

    def soil(self):
        """The clay that the soil map gives for every cell."""
        clay = np.where(self.inside, self.case.fields["clay"].values, np.nan)
        low, high = np.nanpercentile(clay, [1, 99])
        at = self.smooth(np.where(np.isfinite(clay), clay, low))
        return self.draw(SOIL(np.clip((at - low) / (high - low), 0, 1))[
            ..., :3] * self.light(0.55), "#8a5a3a", thick=10)

    def plants(self):
        """The vegetation classes."""
        rows, cols = self.grid.shape
        row = np.clip(np.rint(self.row).astype(int), 0, rows - 1)
        col = np.clip(np.rint(self.col).astype(int), 0, cols - 1)
        return self.draw(class_colors(self.case)[row, col] * self.light(0.55),
                         "#2f5e42", thick=10)

    def weather(self):
        """The precipitation of the whole period, a tile for each cell of the
        weather."""
        f = self.case.forcing
        total = np.nansum(f.values["precipitation"], axis=0)
        low, high = total[f.needed].min(), total[f.needed].max()
        lon, lat = Transformer.from_crs(
            self.grid.crs, f.crs, always_xy=True).transform(
                self.grid.west + (self.col + 0.5) * self.grid.dx,
                self.grid.north - (self.row + 0.5) * self.grid.dy)
        row = (lat - f.y[0]) / (f.y[1] - f.y[0])
        col = (lon - f.x[0]) / (f.x[1] - f.x[0])
        r, c = np.rint(row).astype(int), np.rint(col).astype(int)
        rim = 2 * np.maximum(abs(row - r), abs(col - c)) > 0.88
        r, c = np.clip(r, 0, len(f.y) - 1), np.clip(c, 0, len(f.x) - 1)
        color = RAIN(np.clip((total[r, c] - low) / (high - low), 0, 1)
                     ** 0.85)[..., :3]
        return self.draw(np.where(rim[..., None], 1.0, color), "#3a6fb5",
                         thick=12, flat=True)


def class_colors(case):
    """The color of the vegetation class of every cell of the grid."""
    values = case.fields["vegetation_class"].values
    out = np.ones((*values.shape, 3))
    for number, kind in enumerate(case.vegetation.classes, start=1):
        out[values == number] = to_rgb(PLANTS[kind.name])
    return out


def smaller(picture, times):
    """The picture with each block of pixels as one, edges included."""
    h, w = (n // times * times for n in picture.shape[:2])
    color, alpha = picture[:h, :w, :3], picture[:h, :w, 3:]

    def blocks(q):
        return q.reshape(h // times, times, w // times, times, -1).mean(
            axis=(1, 3))
    seen = blocks(alpha)
    return np.clip(np.concatenate([
        blocks(color * alpha) / np.maximum(seen, 1e-6), seen], axis=-1), 0, 1)
