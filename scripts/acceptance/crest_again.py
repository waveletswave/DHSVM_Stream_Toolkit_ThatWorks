"""What EF5 should make of a standard case, by a second program (for T20).

It reads the files of the case and makes from them, without a line of
casewright, what the package makes for EF5 and what EF5 makes of it at ac5b513:

- precipitation and evapotranspiration of every cell of the basin in every
  step, from the nearest place of the forcing;
- wm, b and fc from the soil, and rasters at the centres of the cells;
- the water balance of CREST, in 8-byte numbers (CRESTModel.cpp:130-279);
- the water that is on the ground, in the interflow store and in the channels
  when a run ends, from the four files of its state (KinematicRoute.cpp:
  108-111, 277-416);
- the reference evapotranspiration itself, after ASCE-EWRI (2005).
"""

import json
from pathlib import Path

import netCDF4
import numpy as np
import pyogrio
import pyproj
import rasterio
from scipy.spatial import cKDTree

EAST = {1: (0, 1), 2: (1, 1), 4: (1, 0), 8: (1, -1), 16: (0, -1),
        32: (-1, -1), 64: (-1, 0), 128: (-1, 1)}    # ESRI's codes


class Case:
    """The files of a standard case."""

    def __init__(self, folder):
        folder = Path(folder)
        self.manifest = json.loads((folder / "manifest.json").read_text())
        with netCDF4.Dataset(folder / "terrain.nc") as nc:
            nc.set_auto_mask(False)
            self.inside = nc["basin_mask"][:] == 1
            self.row, self.col = np.nonzero(self.inside)
            self.x, self.y = nc["x"][:][self.col], nc["y"][:][self.row]
            self.size = float(nc["x"][1] - nc["x"][0])
            self.crs = nc["crs"].crs_wkt
            self.maps = {name: nc[name][:].reshape(-1, *self.inside.shape)[
                0][self.inside] for name in (
                    "elevation", "flow_direction", "drainage_area",
                    "soil_class", "soil_depth", "vegetation_class")}
        self.forcing = folder / "forcing.nc"
        self.channels = pyogrio.read_dataframe(
            folder / "network.gpkg", layer="channel_cells",
            read_geometry=False)

    def nearest(self):
        """The place in the forcing that is nearest to each cell, on the map
        of the case."""
        with netCDF4.Dataset(self.forcing) as nc:
            nc.set_auto_mask(False)
            x, y = nc["x"][:], nc["y"][:]
            if self.manifest["forcing"]["form"] == "grid":
                used = np.nonzero(nc["needed"][:] == 1)
                x, y = pyproj.Transformer.from_crs(
                    nc["crs"].crs_wkt, self.crs, always_xy=True).transform(
                        x[used[1]], y[used[0]])
            else:
                used = (np.arange(len(x)),)
        _, place = cKDTree(np.c_[x, y]).query(np.c_[self.x, self.y])
        return tuple(axis[place] for axis in used)

    def series(self, name, each=1):
        """A variable of the forcing in every cell of the basin and every
        step of ``each`` intervals: the mean over the step in mm/h."""
        with netCDF4.Dataset(self.forcing) as nc:
            nc.set_auto_mask(False)
            hours = np.diff(nc["time_bnds"][:], axis=1) / 3600
            values = nc[name][:].astype("float64")
        values = values[(slice(None), *self.nearest())]
        steps = len(values) // each
        return values.reshape(steps, each, -1).sum(axis=1) \
            / hours.reshape(steps, each).sum(axis=1)[:, None]

    def ends(self, each=1):
        """The end of every step."""
        with netCDF4.Dataset(self.forcing) as nc:
            nc.set_auto_mask(False)
            return nc["time_bnds"][:][each - 1::each, 1].astype(
                "datetime64[s]")

    def soil(self):
        """wm, mm, b and fc, mm/h, of every cell."""
        thick = np.array(self.manifest["soil"]["layers"])
        found = {"wm": [], "b": [], "fc": []}
        for item in self.manifest["soil"]["classes"]:
            v = {key: np.array(value) for key, value
                 in item["values"].items()}
            found["wm"].append(sum(1000 * (v["field_capacity"]
                                           - v["wilting_point"]) * thick))
            found["b"].append(np.average(1 / v["pore_size_distribution"],
                                         weights=thick))
            found["fc"].append(3.6e6 / np.average(
                1 / v["vertical_conductivity"], weights=thick))
        return {key: np.array(value)[self.maps["soil_class"].astype(int) - 1]
                for key, value in found.items()}

    def raster(self, path, factor):
        """The numbers of a raster in the coordinate system of the case, at
        the centres of the cells."""
        with rasterio.open(path) as src:
            values, place = src.read(1), src.transform
        return factor * values[
            np.floor((place.f - self.y) / -place.e).astype(int),
            np.floor((self.x - place.c) / place.a).astype(int)].astype(float)

    def lengths(self):
        """How far it is from each cell to the next, m."""
        steps = np.array([EAST[code] for code
                          in self.maps["flow_direction"].astype(int)])
        return self.size * np.hypot(*steps.T)

    def grass(self):
        """The reference evapotranspiration of every interval at the places
        of the forcing that serve the basin, mm: ASCE-EWRI (2005), Eq. 1 with
        the numbers of Table 1 for short grass and hours. Then the case's
        own, and where the net radiation is so close to 0 that the last digit
        of a constant decides between day and night."""
        with netCDF4.Dataset(self.forcing) as nc:
            nc.set_auto_mask(False)
            hours = float(np.diff(nc["time_bnds"][0])[0] / 3600)
            used = nc["needed"][:] == 1 if "needed" in nc.variables \
                else slice(None)
            t, wind, rh, sun, sky, given = (
                nc[name][:][:, used].astype("float64") for name in (
                    "air_temperature", "wind_speed", "relative_humidity",
                    "shortwave", "longwave", "reference_evapotranspiration"))
            ground = nc["elevation"][:][used]
        height = self.manifest["forcing"]["settings"]["wind_height_m"]
        u2 = wind * 4.87 / np.log(67.8 * height - 5.42)
        es = 0.6108 * np.exp(17.27 * t / (t + 237.3))
        slope = 4098 * es / (t + 237.3) ** 2
        gamma = 0.000665 * 101.3 * ((293 - 0.0065 * ground) / 293) ** 5.26
        rn = 0.0036 * (0.77 * sun + sky) - 2.042e-10 * (t + 273.16) ** 4
        day = rn > 0
        g = np.where(day, 0.1, 0.5) * rn
        made = (0.408 * slope * (rn - g) + gamma * 37 / (t + 273) * u2 * es
                * (1 - rh / 100)) / (slope + gamma * (
                    1 + np.where(day, 0.24, 0.96) * u2))
        return np.maximum(made * hours, 0), given, np.abs(rn) < 0.001


def water_balance(rain, evaporation, hours, *, wm, b, im, ke, fc, iwu):
    """CREST over the basin. ``rain`` and ``evaporation`` are mm/h, as (step,
    cell); a parameter is a number or one for each cell, in the units of the
    configuration. Returns, for every step, the means over the basin of the
    soil water in % of ``wm`` and of the fast and the slow flow in mm; and
    for every cell the fast and the slow flow of the whole run, mm."""
    cells = rain.shape[1]
    wm, b, im, ke, fc = (np.broadcast_to(np.asarray(v, "float64"), cells)
                         for v in (wm, b, np.asarray(im) / 100, ke, fc))
    water = iwu / 100 * wm
    full = wm * (1 + b)
    table = np.empty((3, len(rain)))
    totals = np.zeros((2, cells))
    for step, (p, e) in enumerate(zip(rain * hours, evaporation * hours)):
        e = e * ke
        wet = p > e
        surplus = np.where(wet, p - e, 0)
        soil = surplus * (1 - im)
        level = full * (1 - (1 - water / wm) ** (1 / (1 + b)))
        over = soil + level >= full
        taken = np.where(over, wm - water, wm * (
            (1 - level / full) ** (1 + b)
            - np.maximum(1 - (level + soil) / full, 0) ** (1 + b)))
        taken = np.minimum(taken, soil)
        runoff = soil - taken
        after = np.where(wet, water + taken,
                         np.maximum(water - (e - p) * water / wm, 0))
        slow = np.where(wet, np.minimum(
            runoff, (water + after) / wm / 2 * fc * hours), 0)
        fast = np.where(wet, runoff - slow + surplus - soil, 0)
        water = after
        table[:, step] = (100 * water / wm).mean(), fast.mean(), slow.mean()
        totals += fast, slow
    return table, totals


def water_left(case, folder, stamp, hours, alpha, beta, alpha0):
    """The water in a finished run of EF5, m3: on the ground, in the
    interflow store, in the channels; and which cells of the basin are
    channels of EF5: the only ones where water from the ground enters."""
    state = {}
    for name in ("kwr_pCQ", "kwr_pOQ", "kwr_IR"):
        with rasterio.open(Path(folder) / f"{name}_{stamp}.tif") as src:
            state[name] = src.read(1)[case.inside].astype("float64")
    channel, area = state["kwr_pOQ"] > 0, case.size ** 2
    ground = np.where(channel, state["kwr_pOQ"], state["kwr_pCQ"])
    return {
        "on_the_ground": float((alpha0 * ground ** 0.6).sum() * area),
        "interflow": float(state["kwr_IR"].sum() * 3.6 * hours * area),
        "in_channels": float((alpha * state["kwr_pCQ"] ** beta
                              * case.lengths())[channel].sum())}, channel
