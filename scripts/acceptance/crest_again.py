"""What EF5 should make of a standard case, by a second program (for T20).

It reads the files of the case and makes from them, without a line of
casewright, what the package makes for EF5 and what EF5 makes of it at ac5b513:

- precipitation and evapotranspiration of every cell of the basin in every
  step, from the nearest place of the forcing or from all, by their distance;
- the temperature of every cell, at its own height;
- wm, b and fc from the soil, and rasters at the centres of the cells;
- the snow of Snow-17 with its faults, and without them (Snow17Model.cpp:
  132-336): in 8-byte numbers, and in 4-byte numbers that are rounded where
  EF5 rounds them;
- the water balance of CREST, in 8-byte numbers (CRESTModel.cpp:130-279);
- the interflow on its way to a channel, by Darcy's equation where the
  parameters are derived from the case, and else by EF5's rule for ``under``
  and ``leaki`` (KinematicRoute.cpp:310-341, 518-592);
- the water that is on the ground, in the interflow store and in the channels
  when a run ends, from the four files of its state (KinematicRoute.cpp:
  108-111, 277-416);
- the reference evapotranspiration itself, after ASCE-EWRI (2005).
"""

import ctypes
import ctypes.util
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


class Rows:
    """A table (step, cell) whose rows are made when they are asked for: the
    whole of a large basin does not fit into the memory."""

    def __init__(self, steps, cells, row):
        self.shape, self.row = (steps, cells), row

    def __len__(self):
        return self.shape[0]

    def __iter__(self):
        return map(self.row, range(len(self)))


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

    def spread(self):
        """A function that makes the numbers of the cells from those of the
        places in the forcing: a cell has that of the nearest place on the map
        of the case, or the mean of all with the inverse squares of their
        distances as weights, as the case says."""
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
        if self.manifest["forcing"]["interpolation"] == "nearest":
            _, place = cKDTree(np.c_[x, y]).query(np.c_[self.x, self.y])
            return lambda numbers: numbers[used][place]
        weights = 1 / np.maximum(1e-9, (x[:, None] - self.x) ** 2
                                 + (y[:, None] - self.y) ** 2)
        weights /= weights.sum(axis=0)
        # `@` starts threads of its own, too many beside other programs
        return lambda numbers: np.einsum("p,pc->c", numbers[used], weights)

    def series(self, name, each=1):
        """A variable of the forcing in every cell of the basin and every
        step of ``each`` intervals: the mean over the step in mm/h."""
        return np.array(list(self.rows(name, each)))

    def rows(self, name, each=1):
        """The same, row by row."""
        with netCDF4.Dataset(self.forcing) as nc:
            nc.set_auto_mask(False)
            hours = np.diff(nc["time_bnds"][:], axis=1) / 3600
            values = nc[name][:].astype("float64")
        steps, spread = len(values) // each, self.spread()
        means = values.reshape(steps, each, *values.shape[1:]).sum(axis=1) \
            / hours.reshape(steps, each).sum(axis=1).reshape(
                -1, *[1] * (values.ndim - 1))
        return Rows(steps, len(self.row), lambda step: spread(means[step]))

    def temperature(self, lapse_rate, each=1):
        """The mean of the temperature over every step at the height of every
        cell, degC, as the 4-byte numbers of a file, row by row."""
        with netCDF4.Dataset(self.forcing) as nc:
            nc.set_auto_mask(False)
            values = nc["air_temperature"][:].astype("float64")
            there = nc["elevation"][:].astype("float64")
        spread, steps = self.spread(), len(values) // each
        means = values.reshape(steps, each, *values.shape[1:]).mean(axis=1)
        here = spread(there)        # the height that the weather is from
        warmer = lapse_rate * (self.maps["elevation"].astype("float64") - here)
        return Rows(steps, len(self.row), lambda step: (
            spread(means[step]) + warmer).astype("float32"))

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

    def numbers(self, given, names):
        """Parameters of a configuration, {name: a number or one for each
        cell}."""
        def number(name, value):
            if value == "derived":
                return self.soil()[name]
            return self.raster(value["path"], value["factor"]) \
                if isinstance(value, dict) else value
        return {name: number(name, given[name]) for name in names}

    def lengths(self):
        """How far it is from each cell to the next, m."""
        return self.size * np.hypot(*self.steps())

    def steps(self):
        """The way from each cell to the next, in rows and in columns."""
        return np.array([EAST[code] for code
                         in self.maps["flow_direction"].astype(int)]).T

    def next_cells(self):
        """The number of the cell that each cell drains into, -1 where that
        is outside the basin; and which cells are channels."""
        number = np.full(np.add(self.inside.shape, 2), -1)
        number[1:-1, 1:-1][self.inside] = np.arange(len(self.row))
        down, across = self.steps()
        channel = np.zeros(self.inside.shape, bool)
        channel[self.channels.row, self.channels.col] = True
        return (number[self.row + 1 + down, self.col + 1 + across],
                channel[self.inside])

    def slope(self):
        """How far the land falls from each cell to the next, over the
        distance. A cell that does not fall gets the drop to the first lower
        point that its water comes to, over the length of the way there: the
        ground of another cell, or the bed of a channel. It is 1 m over the
        whole way where the water leaves the basin before that."""
        after, _ = self.next_cells()
        ground = np.full(self.inside.shape, np.nan)
        ground[self.inside] = self.maps["elevation"]
        z = ground[self.inside].tolist()
        for cell in self.channels.itertuples():
            ground[cell.row, cell.col] -= cell.cut_depth
        low = ground[self.inside].tolist()
        far = np.where(after < 0, self.size, self.lengths())
        found = np.empty(len(z))
        for cell, height in enumerate(z):
            at, way = after[cell], far[cell]
            if at >= 0 and z[at] < height:
                found[cell] = (height - z[at]) / way
                continue
            while at >= 0 and low[at] >= height:
                way += far[at]
                at = after[at]
            found[cell] = (1 if at < 0 else height - low[at]) / way
        return found

    def slope_of_ef5(self):
        """The slope to the next cell that EF5 takes: from whole metres of
        elevations with three decimals, and with a drop of 1 m at least."""
        after, _ = self.next_cells()
        z = np.trunc(self.maps["elevation"].astype(float).round(3))
        return np.maximum(np.where(after < 0, 1, z - z[after]), 1) \
            / self.lengths()

    def hillside(self):
        """For each cell the speed of the interflow by Darcy's equation, m/s,
        and what the soil can hold of it, m. The conductivity is the mean of
        K exp(-f z) at a thousand depths z; what drains is what the soil
        holds above its field capacity."""
        depth = self.maps["soil_depth"].astype(float)
        *upper, last = self.manifest["soil"]["layers"]
        assert (depth >= sum(upper) + last).all()
        k, room = np.empty((2, len(depth)))
        for number, item in enumerate(self.manifest["soil"]["classes"], 1):
            soil = {key: np.array(value) for key, value
                    in item["values"].items()}
            here = self.maps["soil_class"] == number
            z = depth[here, None] * (np.arange(1000) + 0.5) / 1000
            k[here] = soil["lateral_conductivity"] * np.exp(
                -soil["exponential_decrease"] * z).mean(axis=1)
            # the last layer goes on to the lower end of the soil
            room[here] = sum(
                share * thick for share, thick in zip(
                    soil["porosity"] - soil["field_capacity"],
                    [*upper, depth[here] - sum(upper)]))
        return k * self.slope() / (room / depth), room

    def interflow(self, hours, under, leaki):
        """The share of the interflow of each cell that is in the next one
        after a step, and the number of that cell: -1 where it is a channel,
        and -2 for a channel cell itself. The share of a channel cell is 1,
        for all that forms there is in the channel after the step."""
        after, channel = self.next_cells()
        into, step = channel[after], 3600 * hours / self.lengths()
        if under == leaki == "derived":
            share = self.hillside()[0] * step
        else:
            # all that leaves a cell beside a channel is in the channel after
            # a step
            share = leaki * np.where(
                into, 1, under * np.sqrt(self.slope_of_ef5()) * step)
        share[channel] = 1
        if share.max() > 1:
            raise SystemExit("some interflow crosses a cell in less than a "
                             "step, which is not in this program")
        return share, np.where(channel, -2, np.where(into, -1, after))

    def overfull(self, hours, under, leaki):
        """In how many cells there would be more interflow than the soil has
        room for, if the mean precipitation of the year fell for ever and all
        of it became interflow."""
        share, after = self.interflow(hours, under, leaki)
        _, channel = self.next_cells()
        rain = np.mean([row.mean() for row in self.rows("precipitation")])
        # one for every cell of the hillside that drains through a cell
        drained, on_its_way = np.zeros(len(share)), np.nonzero(~channel)[0]
        while len(on_its_way):
            np.add.at(drained, on_its_way, 1)
            on_its_way = after[on_its_way]
            on_its_way = on_its_way[on_its_way >= 0]
        return int((rain * hours * drained
                    > share * 1000 * self.hillside()[1]).sum())

    def grass(self, each=1):
        """The reference evapotranspiration of every interval at the places
        of the forcing that serve the basin, mm: ASCE-EWRI (2005), Eq. 1 with
        the numbers of Table 1 for short grass and hours, from the means of
        the weather over ``each`` intervals. Then the case's own, and where
        the net radiation is so close to 0 that the last digit of a constant
        decides between day and night."""
        with netCDF4.Dataset(self.forcing) as nc:
            nc.set_auto_mask(False)
            hours = each * float(np.diff(nc["time_bnds"][0])[0] / 3600)
            used = nc["needed"][:] == 1 if "needed" in nc.variables \
                else slice(None)
            ground = nc["elevation"][:][used]
            t, wind, rh, sun, sky = (
                nc[name][:][:, used].astype("float64").reshape(
                    -1, each, len(ground)).mean(axis=1) for name in (
                        "air_temperature", "wind_speed", "relative_humidity",
                        "shortwave", "longwave"))
            given = nc["reference_evapotranspiration"][:][:, used]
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


FAULTS = "season", "step", "ripe"
wide = np.float64


def of_c(name):
    """A function of the C library with 4-byte numbers, as EF5 calls it. The
    ones of numpy may differ in the last digit."""
    function = ctypes.CDLL(ctypes.util.find_library("m"))[name]
    function.restype = ctypes.c_float
    function.argtypes = [ctypes.c_float] * (1 + (name == "powf"))
    return np.vectorize(function, otypes=["float32"])


FUNCTIONS = {np.float32: [of_c(name) for name in ("sinf", "expf", "powf")],
             np.float64: [np.sin, np.exp, np.power]}


class Snow:
    """The snow in every cell by Snow-17, as EF5 has it. ``mended`` names
    those of FAULTS that it shall not have:

    season  the melt factor is that of Anderson (2006), and not EF5's with
            the parenthesis in the wrong place (lines 143-144)
    step    what makes snow colder in a day is that of steps of 6 h: the share
            of a step in 6 h counts once, and not a second time within the
            melt factor (145-148, 204-208)
    ripe    when snow gets ripe that had to freeze some water first, the
            liquid that this new ice can hold stays in it, and is not lost
            (276-286)

    ``number`` is the kind of its numbers. EF5 has 4-byte numbers between
    8-byte constants. With numpy.float32 each is rounded where EF5 rounds it,
    and what comes out is EF5's to the last digit. With numpy.float64 the same
    equations are not rounded on their way.

    A parameter is a number or one for each cell, in the units of the
    configuration; ``height`` is that of the cells in m. After every step
    ``ice``, ``liquid``, ``deficit`` and ``ati`` are the states of EF5, and
    ``lost`` is the water that has been lost so far, mm.
    """

    def __init__(self, height, hours, mended=(), number=np.float64, *, uadj,
                 mbase, mfmax, mfmin, tipm, nmf, plwhc, scf):
        assert set(mended) <= set(FAULTS)
        f = self.number = number
        self.sine, self.exp, self.power = FUNCTIONS[number]
        self.hours, self.part, self.mended = f(hours), f(hours) / f(6), mended
        height = f(wide(f(np.asarray(height, "float64").round(3))) / 100)
        self.pressure = f(33.86 * (29.9 - 0.335 * wide(height) + 0.00022
                                   * wide(self.power(height, f(2.4)))))
        (self.wind, self.base, self.most, self.least, memory, self.chill,
         self.holds, self.catch) = (
            np.broadcast_to(f(value), len(height)) for value in (
                uadj, mbase, mfmax, mfmin, tipm, nmf, plwhc, scf))
        self.memory = f(1 - wide(self.power(f(1 - wide(memory)), self.part)))
        self.ice, self.liquid, self.deficit, self.ati = np.zeros(
            (4, len(height)), number)
        self.lost = np.zeros(len(height))

    def factor(self, end):
        """The melt factor in 6 h in the step that ends at this time."""
        f, year = self.number, end.astype("datetime64[Y]")
        day = int((end.astype("datetime64[D]")
                   - year.astype("datetime64[D]")).astype(int))
        season = self.sine(f((day - 81 * 2 * np.pi) / 366))
        if "season" in self.mended:
            march = (year.astype("datetime64[M]") + 2).astype(
                "datetime64[D]") + 20
            season = np.sin(2 * np.pi * (
                end.astype("datetime64[D]") - march).astype(int) / 366)
        return f(0.5 * wide(season) + 0.5) * (
            self.most - self.least) + self.least

    def step(self, rain, temperature, end):
        """A step that ends at this time, with ``rain`` in mm/h. Returns the
        water that leaves the snow or falls where none is, mm/h."""
        f, hours, factor = self.number, self.hours, self.factor(end)
        t, falls = f(temperature), f(rain) * hours
        new = np.where(t < 1, falls * self.catch, f(0))
        wet = np.where(t < 1, f(0), falls)
        self.ice = self.ice + new
        cold = np.minimum(t, f(0))
        self.ati = np.minimum(np.where(
            new > 1.5 * hours, cold,
            self.ati + self.memory * (t - self.ati)), f(0))
        share = factor if "step" in self.mended else self.part * factor
        self.deficit = self.deficit + f(-wide(cold * new) / 160) + f(
            wide(self.chill) * (wide(hours) / 6) * wide(share / self.most)
            * wide(self.ati - cold))
        melt = np.maximum(self.melt(t, wet, self.part * factor), f(0))
        gone = melt >= self.ice
        water = np.where(gone, self.ice + self.liquid, melt) + wet
        self.ice = np.where(gone, f(0), self.ice - melt)
        # some of it freezes, some stays between the ice, the rest leaves
        most = 0.33 * wide(self.ice)
        self.deficit = np.maximum(np.where(
            wide(self.deficit) > most, f(most), self.deficit), f(0))
        room, frost = self.holds * self.ice, self.deficit * (1 + self.holds)
        ripe = ~gone & (water + self.liquid > frost + room)
        soaks = ~gone & ~ripe & (water >= self.deficit)
        leaves = np.where(ripe, water + self.liquid - room - frost,
                          np.where(gone, water, f(0)))
        spare = self.holds * self.deficit * ripe
        if "ripe" in self.mended:
            room = room + spare
        else:
            self.lost = self.lost + spare
        self.liquid = np.select(
            [gone, ripe, soaks], [f(0), room, self.liquid + water
                                  - self.deficit], self.liquid)
        freezes = np.select([gone, ripe | soaks], [f(0), self.deficit], water)
        self.ice, self.deficit = self.ice + freezes, self.deficit - freezes
        self.ati = np.where(self.deficit == 0, f(0), self.ati)
        return leaves / hours

    def melt(self, t, wet, factor):
        """What melts at the surface in a step, mm, of ``wet`` mm of rain."""
        f, hours = self.number, self.hours
        melt = np.where(t > self.base, f(
            wide(factor * (t - self.base)) + 0.0125 * wide(wet) * wide(t)),
            f(0))
        pours, = np.nonzero((wet > 0.25 * hours) & (self.ice > 0))
        if len(pours):
            t, wet = t[pours], wet[pours]
            vapour = f(2.7489 * 1e8 * wide(self.exp(f(
                -4278.63 / (wide(t) + 242.792)))))
            glows = f(6.12e-10) * hours * (
                self.power(f(wide(t) + 273), f(4))
                - self.power(f(273), f(4)))
            melt[pours] = glows + f(0.0125 * wide(wet) * wide(t)) + np.maximum(
                f(8.5 * wide(self.wind[pours]) * self.part * (
                    0.9 * wide(vapour) - 6.11
                    + 0.00057 * wide(self.pressure[pours]) * wide(t))), f(0))
        return melt


def under_snow(rain, temperature, ends, snow, look=None):
    """What reaches the soil under ``snow``, mm/h, row by row. After every
    step ``look`` gets its number, its rain and its temperature."""
    rows = zip(range(len(rain)), rain, temperature, ends)

    def row(step):
        number, falls, warm, end = next(rows)
        assert number == step       # the snow of a step is that of all before
        water = snow.step(falls, warm, end)
        if look:
            look(step, falls, warm)
        return water
    return Rows(*rain.shape, row)


def water_balance(rain, evaporation, hours, moves, *, wm, b, im, ke, fc,
                  iwu, room=np.inf):
    """CREST over the basin. ``rain`` and ``evaporation`` are mm/h, as (step,
    cell), and ``moves`` is Case.interflow(); a parameter is a number or one
    for each cell, in the units of the configuration. EF5 has no ``room``: the
    most interflow that a cell can hold, mm, and what is above that at the end
    of a step is in a channel. Returns, for every
    step, the means over the basin of the soil water in % of ``wm``, of the
    fast and the slow flow in mm, of ``rain`` and ``evaporation`` as they
    came, and of the interflow that comes into the channels, from the channel
    cells themselves and from all, in mm; and for every cell the fast and the
    slow flow of the whole run and the interflow that is there at its end,
    mm."""
    cells = rain.shape[1]
    wm, b, im, ke, fc = (np.broadcast_to(np.asarray(v, "float64"), cells)
                         for v in (wm, b, np.asarray(im) / 100, ke, fc))
    water = iwu / 100 * wm
    full = wm * (1 + b)
    table = np.empty((7, len(rain)))
    totals, store = np.zeros((2, cells)), np.zeros(cells)
    share, after = moves
    on_land = after >= 0
    for step, (p, e) in enumerate(zip(rain, evaporation)):
        table[3:5, step] = p.mean(), e.mean()
        p, e = p * hours, e * hours * ke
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
        then = np.where(wet, water + taken,
                        np.maximum(water - (e - p) * water / wm, 0))
        slow = np.where(wet, np.minimum(
            runoff, (water + then) / wm / 2 * fc * hours), 0)
        fast = np.where(wet, runoff - slow + surplus - soil, 0)
        water = then
        table[:3, step] = (100 * water / wm).mean(), fast.mean(), slow.mean()
        totals += fast, slow
        # what comes to a cell moves on in the next step
        store += slow
        gone = store * share
        store += np.bincount(after[on_land], gone[on_land], cells) - gone
        above = np.maximum(store - room, 0)
        store -= above
        table[5:, step] = (gone[after == -2].sum() / cells, (
            gone[~on_land].sum() + above.sum()) / cells)
    return table, totals, store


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
