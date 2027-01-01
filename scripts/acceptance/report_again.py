"""The numbers of a report, computed once more by a second program (for T19).

    python scripts/acceptance/report_again.py CONFIG [INPUT.Chiwawa.Baseline]

CONFIG is the configuration of a case for which `forktail report` was run.
The other file is that of PNNL's Chiwawa example, for the one column of the
report that speaks of it.

This program has no line of Forktail and other readers. It takes the page
with html.parser, the standard case with netCDF4 and, because a GeoPackage is
a database, with sqlite3, and what the models read and wrote with re, csv and
numpy. From these files it computes what stands in each cell of each table,
the numbers of the sentences on the first page and in the parts, and whether
the configuration is printed as it was read, and the words of the user on how
its files were made as they are there. It writes down the commands that make
the case by itself, and it changes the printed configuration as the page says
to see whether that gives the one of the run that comes first.

A number is right if it is the one that is computed here, rounded to the
digits that are printed. A cell with a digit in it of which this program says
nothing is named as not looked at, and so is a table that it does not know.
"""

import argparse
import csv
import hashlib
import heapq
import json
import os
import platform
import re
import shlex
import sqlite3
import subprocess
import sys
from datetime import datetime, timedelta
from decimal import Decimal
from html.parser import HTMLParser
from importlib.metadata import version
from pathlib import Path
from types import SimpleNamespace

import netCDF4
import numpy as np
import pyogrio
import pyproj
import rasterio
import shapely
import yaml

NUMBER = r"([-+]?\d[\d,]*(?:\.\d+)?(?:e[-+]\d+)?)"
WINTER = (11, 12, 1, 2, 3)
HOUR = np.timedelta64(3600, "s")
SQUARE, CUBIC = "km\N{SUPERSCRIPT TWO}", "m\N{SUPERSCRIPT THREE}"
NONE = "\N{EN DASH}"
DEFAULTS = {        # of the configuration, as its commented example has them
    "routing.min_overlap": 0.9, "routing.other_outlets_limit": 0.01,
    "routing.max_outlet_distance": 3, "routing.on_outlet_problem": "stop",
    "routing.max_stranded_share": 0, "channels.manning_n": 0.045,
    "channels.min_slope": 0.0001, "channels.shortest_reach_m": 0,
    "channels.cut_depth": "soil_depth", "channels.cut_depth_fraction": 0.95,
    "channels.hydraulic_geometry": "conterminous_us",
    "dem.as_of": "newest", "dem.margin_m": 2000}
SETTING_UNITS = {
    "routing.channel_area_m2": "m2", "routing.max_outlet_distance": "cells",
    "channels.hydraulic_geometry": "m, drainage area in km2",
    "channels.manning_n": "s m-1/3", "channels.min_slope": "m m-1",
    "channels.shortest_reach_m": "m", "dem.margin_m": "m"}
CURVES = {          # width and depth, Bieger et al. (2015), Table 3
    "atlantic_plain": (2.22, 0.363, 0.24, 0.323),
    "appalachian_highlands": (3.12, 0.415, 0.26, 0.287),
    "interior_plains": (2.56, 0.351, 0.38, 0.191),
    "rocky_mountain_system": (1.24, 0.435, 0.23, 0.225),
    "intermontane_plateau": (1.11, 0.415, 0.07, 0.329),
    "pacific_mountain_system": (2.76, 0.399, 0.23, 0.294),
    "conterminous_us": (2.70, 0.352, 0.30, 0.213)}
DRAINED = {         # by the streams behind them, km2, Table 2 there
    "atlantic_plain": (0.8, 2815), "appalachian_highlands": (0.2, 2435),
    "interior_plains": (0.5, 155213), "rocky_mountain_system": (0.4, 25201),
    "intermontane_plateau": (9.4, 19632),
    "pacific_mountain_system": (16, 20927),
    "conterminous_us": (0.2, 155213)}
MEANS = {           # that are likely on land, docs/plan/PLAN.md 2.5
    "air_temperature": (-40, 40), "wind_speed": (0.1, 20),
    "relative_humidity": (5, 100),
    "shortwave": (0.05, 0.9),           # of the light above the atmosphere
    "longwave": (100, 500),
    "precipitation": (10, 18250)}       # mm a year, if there are RAIN_DAYS
RAIN_DAYS = 30
PLANTS = {          # what DHSVM calls the numbers of a canopy layer
    "cover": "Fractional Coverage", "trunk space": "Trunk Space",
    "wind attenuation": "Aerodynamic Attenuation",
    "radiation attenuation": "Radiation Attenuation",
    "diffuse transmittance": "Diffuse Radiation Attenuation",
    "light extinction": "Monthly Light Extinction",
    "canopy view adjustment": "Canopy View Adj Factor",
    "snow interception capacity": "Max Snow Int Capacity",
    "mass release drip ratio": "Mass Release Drip Ratio",
    "snow interception efficiency": "Snow Interception Eff",
    "height": "Height", "leaf area index": "{} Monthly LAI",
    "albedo": "{} Monthly Alb", "minimum resistance": "Minimum Resistance",
    "maximum resistance": "Maximum Resistance",
    "moisture threshold": "Moisture Threshold",
    "vapour pressure deficit": "Vapor Pressure Deficit",
    "light at which the stomata are half open": "Rpc",
    "root fraction": "{} Root Fraction"}
OF_THE_OVERSTORY = tuple(PLANTS)[:10]
OF_A_LAYER = ("Height", "Minimum Resistance", "Maximum Resistance",
              "Moisture Threshold", "Vapor Pressure Deficit", "Rpc")
STRUCTURE = (       # of the input file, no numbers of a class
    "Soil Description", "Number of Soil Layers", "Vegetation Description",
    "Overstory Present", "Understory Present", "Number of Root Zones",
    "Root Zone Depths", "Impervious Fraction")
CONSTANTS = 16
FIXED = "Snow LAI Multiplier", "Outside Basin Value"    # behind those
DHSVMS_OWN = {      # if its input has none, InitConstants.c:127 and 600
    "Max Surface Snow Layer Depth": 0.125, "Fresh Snow Albedo": 0.85}
HERE = Path(__file__).resolve().parent
PROGRAMS = {        # scripts/diagnostics/chiwawa_ef5/setup.sh fetches them
    "forktail": "https://github.com/waveletswave/forktail",
    "casewright": "https://github.com/waveletswave/"
                  "DHSVM_Stream_Toolkit_ThatWorks",     # its name before
    "dhsvm": "https://github.com/pnnl/DHSVM-PNNL at e6f333d",
    "ef5": "https://github.com/chrimerss/EF5 at ac5b513",
    "wader": "https://github.com/waveletswave/wader"}
PINS = HERE.parent / "diagnostics" / "chiwawa_ef5" / "setup.sh"
TRIED = HERE.parents[1] / "docs" / "audit" / "constant_drop_2026_12_31"
#                           the tables of the two programs t27_*.py
WORDS = {           # that the page explains, and what of it has a number
    "Forktail": None, "Configuration": (
        "The file of settings that Forktail read. Part {} has all of it.",
        10), "The user": None, "DHSVM": None, "EF5": None, "wader": None,
    "PNNL": None, "Forcing": None, "State": None, "Reach": None,
    "Daily NSE": ("The efficiency of Nash and Sutcliffe, of the flow of each "
                  "day: {} where two flows are the same on all days, below "
                  "{} where the mean of the other flow would be the better "
                  "guess.", 1, 0)}
OUTCOMES = {"pass": "in order", "skip": "does not apply"}
GOOD, BAD, OPEN = "passed", "not passed", "not done"
MOST, LEAST = 0.001, 0.5    # of the mass error without the rounding of
#                             DHSVM's sums: of the precipitation, mm
TWO_WAYS = 0.0003           # mm, that may lie between such a rounding here
#                             and in the page, which multiplies in 8 bytes
ROUNDED = 0.05              # mm, by which DHSVM may get more or less of that
ENDS_AT = 0.01              # mm, by which the lines of the balance may be off
STEP = 0.1                  # m, between two tiles of a map of elevations
APART = 0.01                # mm, that nothing explains between two numbers
#                             for the water at the start
STAYED = 0.0001, 0.005      # of what runs into the channels, and mm, that
#                             may seem to be lost in them
TOGETHER = "lie on each other"          # what the page says of two curves
NO_ROUNDING = "Rounding does not explain it"    # and of a run that loses water
PASSES = 2.0                # of |t|, below it the drop test is passed
FIVE = 5                    # streams of a group, and cells of the least area


# ------------------------------- the page ------------------------------
class Page(HTMLParser):
    """The tables of a page, {id: rows of texts}, the text of each part, what
    is printed as it is in a file, and what is quoted: each paragraph and
    each piece to be copied. A cell that goes over several rows stands in
    each of them."""

    def __init__(self, text):
        super().__init__(convert_charrefs=True)
        self.tables, self.parts, self.titles = {}, {"": ""}, []
        self.files, self.in_file = [], False
        self.quoted, self.in_quote = [], False
        self.rows = self.over = None
        self.part, self.quiet = "", None
        self.feed(text)
        self.parts = {name: " ".join(said.split())
                      for name, said in self.parts.items()}

    def handle_starttag(self, tag, attrs):
        said = dict(attrs)
        if tag in ("style", "title", "script"):
            self.quiet = tag
        if tag == "h2":
            self.part = said["id"]
            self.parts[self.part] = ""
        elif tag == "table":
            self.rows = self.tables[said["id"]] = []
            self.over = {}
        elif tag == "tr":
            self.rows.append([])
            self._carry()
        elif tag in ("td", "th"):
            self.rows[-1].append("")
            if "rowspan" in said:
                self.over[len(self.rows[-1]) - 1] = int(said["rowspan"])
        elif tag in ("br", "li") and self.rows and self.rows[-1][-1]:
            self.rows[-1][-1] += "\n"
        elif tag == "blockquote":
            self.in_quote = True
        elif self.in_quote:
            self.quoted.append([tag, ""])
        elif tag == "pre":
            self.files.append("")
            self.in_file = True

    def handle_endtag(self, tag):
        if tag == self.quiet:
            self.quiet = None
        elif tag == "blockquote":
            self.in_quote = False
        elif tag in ("td", "th"):
            self._carry()
        elif tag == "table":
            self.rows = None
        elif tag == "pre":
            self.in_file = False
        elif tag in ("p", "li", "figcaption", "h2", "h3", "caption"):
            self.parts[self.part] += " "

    def handle_data(self, data):
        if self.quiet:
            if self.quiet == "title":
                self.titles.append(data)
            return
        if self.in_file:
            self.files[-1] += data
        if self.in_quote:
            self.quoted[-1][1] += data
        if self.rows:
            self.rows[-1][-1] += data
        elif self.rows is None:
            self.parts[self.part] += data

    def _carry(self):
        """Take a cell of the row above, if it goes on to this place."""
        place = len(self.rows[-1])
        left = self.over.get(place, 1)
        if left > 1 and len(self.rows[-2]) > place:
            self.over[place] = left - 1
            self.rows[-1].append(self.rows[-2][place])
            self._carry()


def is_same(text, value):
    """Whether a printed number is ``value``, to the digits that it has. For
    two numbers: whether it lies between them."""
    said = Decimal(text.replace(",", ""))
    digit = 10.0 ** said.as_tuple().exponent
    low, high = value if isinstance(value, tuple) else (value, value)
    rest = 0.5 * digit * (1 + 1e-6) + 1e-9 * abs(high)
    return low - rest <= float(said) <= high + rest


def agrees(text, wanted):
    """Whether a text is the wanted one: a text; a number; or a text with {}
    in the place of each number, and these."""
    if isinstance(wanted, str):
        return text == wanted
    if not isinstance(wanted, tuple):
        wanted = "{}", wanted
    said, *values = wanted
    found = re.fullmatch(re.escape(said).replace(r"\{\}", NUMBER), text)
    return bool(found) and len(found.groups()) == len(values) and all(
        map(is_same, found.groups(), values))


def three(values, factor=1):
    """The smallest, the middle and the largest number, or the only one."""
    values = np.asarray(values, "float64") * factor
    if values.min() == values.max():
        return "{}", values[0]
    return "{} / {} / {}", values.min(), np.median(values), values.max()


def share(part):
    """A part of 1 in % with one decimal; a small one is not 0."""
    return "< 0.1" if 0 < part < 0.0005 else 100 * part


def signed(value):
    """The sign that a difference has in the page is not looked at apart:
    the number has it, and a + is one of Decimal's."""
    return NONE if value is None else value


# --------------------------- files of the models -----------------------
def entries(path):
    """The input file of DHSVM as {section: {key: (value, remark)}}."""
    found, section = {}, None
    for line in Path(path).read_text().splitlines():
        head = re.fullmatch(r"\s*\[(.+)\]\s*", line.partition("#")[0])
        pair = re.match(r"\s*([^#=]+?)\s*=\s*([^#]*?)\s*(?:#\s*(.*))?$", line)
        if head:
            section = found.setdefault(head[1], {})
        elif pair:
            section[pair[1]] = pair[2], (pair[3] or "").strip()
    return found


def streamflow(path):
    """The flow that DHSVM writes for every step, m3: the times where they
    begin, and {name of a reach: numbers}."""
    with open(path) as file:
        names = [name.strip('"') for name in file.readline().split()[1:]]
        rows = [line.split() for line in file]
    numbers = np.array([row[1:] or ["nan"] * len(names) for row in rows],
                       "float64")
    return moments([row[0] for row in rows], "%m.%d.%Y-%H:%M:%S"), dict(
        zip(names, numbers.T))


def discharge(path):
    """What EF5 writes: the times at which the steps end, UTC, and m3/s."""
    times, found = {}, {}
    with open(path, newline="") as file:
        for time, gauge, flow in csv.reader(file):
            times[time] = None
            found.setdefault(gauge, []).append(float(flow))
    return moments(times, "%Y-%m-%d %H:%M"), {
        name: np.array(flow) for name, flow in found.items()}


def table_of_flow(path):
    """A table of a user: the times in its first column, and m3/s."""
    with open(path, newline="") as file:
        rows = [row for row in csv.reader(file) if row[0][:1] != "#"]
    numbers = np.array([[part or "nan" for part in row[1:]]
                        for row in rows[1:]], "float64")
    return np.array([row[0] for row in rows[1:]], "datetime64[s]"), dict(
        zip([name.strip() for name in rows[0][1:]], numbers.T))


def moments(texts, form):
    return np.array([datetime.strptime(text, form) for text in texts],
                    "datetime64[s]")


def percent(new, old):
    return None if old == 0 else 100 * (new / old - 1)


# -------------------------------- a case -------------------------------
class Case:
    """The files of a case, and what each table of its report has to say."""

    def __init__(self, config, example=None):
        self.path = Path(config).resolve()
        self.now = yaml.safe_load(self.path.read_text())
        self.report = self.now.get("report") or {}
        self.out = self.path.parent / self.now["case"]["output_dir"]
        self.read = yaml.safe_load((self.out / "build.yaml").read_text())
        self.example = example
        case = self.out / "standard_case"
        self.manifest = json.loads((case / "manifest.json").read_text())
        self.network = sqlite3.connect(case / "network.gpkg")
        self.terrain = netCDF4.Dataset(case / "terrain.nc")
        self.ground, self.water = None, {}      # see cells() and held()
        self.rain = None                        # see of_its_rain()
        self.forcing = netCDF4.Dataset(case / "forcing.nc")
        for file in (self.terrain, self.forcing):
            file.set_auto_mask(False)
        self.inside = self.terrain["basin_mask"][:] == 1
        self.x, self.y = self.terrain["x"][:], self.terrain["y"][:]
        self.size = float(self.x[1] - self.x[0])
        self.models = [name for name in ("dhsvm", "ef5")
                       if (self.out / name).is_dir()]
        self.dhsvm = entries(self.out / "dhsvm" / "INPUT") \
            if "dhsvm" in self.models else {}
        self.clock = int(float(self.dhsvm["AREA"]["Time Zone Meridian"][0])
                         / 15) * HOUR if self.dhsvm else 0 * HOUR
        path = self.report.get("wader")
        self.wader = json.loads((self.path.parent / path).read_text()) \
            if path else None
        self.known = {item["rule"]: item for item
                      in self.report.get("expected_findings", ())}
        self.beside, self.above, self.test = {}, None, None

    def rows(self, names, table, more=""):
        """Columns of a table of the network."""
        return self.network.execute(
            f"SELECT {names} FROM {table} {more}").fetchall()

    def given(self, key, section=None):
        """A value of the configuration that the build read, or None."""
        found = self.read
        for name in key.split("."):
            found = found.get(name) if isinstance(found, dict) else None
        return found

    def tables(self):
        """{table: its rows}, each a list of what its cells say."""
        made = {name: list(make()) for name, make in (
            ("beside", self.compared_with), ("checks", self.checks),
            ("words", lambda: map(list, WORDS.items())),
            ("outlets", self.outlets), ("stranded", self.stranded),
            ("reaches", self.reaches), ("drops", self.drops),
            ("soil_classes", lambda: self.classes("soil", "Soil")),
            ("vegetation_classes",
             lambda: self.classes("vegetation", "Vegetation")),
            ("weather", self.weather), ("months", self.months),
            ("means", self.means), ("unexpected", self.unexpected),
            ("lost", self.missed), ("expected", self.expected),
            ("rules", self.rules), ("steps", self.steps),
            ("balance", self.balance), ("data", self.data),
            ("flows", self.given_flows), ("settings", self.settings),
            ("constants", self.constants), ("fixed", self.fixed),
            ("options", self.options), ("ef5", self.ef5),
            ("software", self.software), ("results", self.results))}
        made |= self.flows() | self.soils() | self.plants()
        return {name: rows for name, rows in made.items() if rows}

    # -------------------------- the input ------------------------------
    def input_of(self, model):
        """The files that a model reads in its folder."""
        folder = self.out / model
        own = {"dhsvm": ("INPUT", "input", "forcing", "state"),
               "ef5": ("control.txt", "terrain", "precip", "pet", "temp",
                       "parameters")}[model]
        found = [path for name in own for path in (
            [folder / name] if (folder / name).is_file()
            else (folder / name).rglob("*")) if path.is_file()]
        if model == "ef5":      # it leaves other states there at its end
            begin = re.search(r"(?m)^TIME_BEGIN=(\d{8})(\d{4})", (
                folder / "control.txt").read_text())
            found += (folder / "states").glob("*_{}_{}.tif".format(
                *begin.groups()))
        return found

    def beside_the_build(self, model):
        """How many files the input of a model has, and which of them the
        build did not write so, by the checksums that it kept."""
        if model not in self.beside:
            kept = dict(line.split("  ", 1)[::-1] for line in (
                self.out / "build.sha256").read_text().splitlines())
            there = {name: total for name, total in kept.items()
                     if name.startswith(f"{model}/")}
            here = {path.relative_to(self.out).as_posix(): digest(path)
                    for path in self.input_of(model)}
            self.beside[model] = len(here), sorted(
                name for name in {*here, *there}
                if here.get(name) != there.get(name))
        return self.beside[model]

    # -------------------------- the basin ------------------------------
    def at_the_edge(self):
        """The cells of the basin that have a neighbour without an elevation,
        so that they lie where the map of the user ends: a text for the sides
        on which they have it, and the numbers in it, or nothing. A cell with
        several such neighbours counts for the first side that is there, and
        one with a corner alone for the side above or below it."""
        ground = np.pad(self.terrain["elevation"][:].astype("float64"), 1,
                        constant_values=np.nan)
        found = dict.fromkeys(("north", "south", "west", "east"), 0)
        for row, col in np.argwhere(self.inside):
            gone = np.isnan(ground[row:row + 3, col:col + 3])
            if gone.any():
                found["north" if gone[0, 1] else "south" if gone[2, 1]
                      else "west" if gone[1, 0] else "east" if gone[1, 2]
                      else "north" if gone[0].any() else "south"] += 1
        there = {side: cells for side, cells in found.items() if cells}
        total = sum(there.values())
        return (f"{{}} cell{'' if total == 1 else 's'}: " + ", ".join(
            f"{{}} in the {side}" for side in there), total,
            *there.values()) if there else ()

    def levels(self):
        """How high the water has to stand in each cell before it runs off
        over the edge of the map, m: in a hollow as high as its rim."""
        ground = np.pad(self.terrain["elevation"][:].astype("float64"), 1,
                        constant_values=np.nan)
        level = np.where(np.isnan(ground), -np.inf, np.inf)
        queue = [(-np.inf, *place) for place
                 in np.argwhere(np.isnan(ground)).tolist()]
        while queue:
            high, row, col = heapq.heappop(queue)
            first = max(row - 1, 0), max(col - 1, 0)
            for place in np.argwhere(level[first[0]:row + 2, first[1]:col + 2]
                                     == np.inf) + first:
                place = tuple(place.tolist())
                level[place] = max(high, ground[place])
                heapq.heappush(queue, (level[place], *place))
        return level[1:-1, 1:-1]

    def outlets(self):
        for reach, row, col, height, area in self.rows(
                "reach_id, row, col, elevation, drainage_area", "outlets",
                "ORDER BY drainage_area DESC"):
            yield [reach, row, col, self.x[col], self.y[row], height,
                   area / 1e6]

    def no_way(self):
        """What wader, not the build, says of water that has no way out."""
        return [result for result in self.wader["results"]
                if result["rule"]["id"] == "DHSVM-NET-014"] \
            if self.wader else []

    def lost(self):
        """Where that is: (x, y, cells, cells in the loop). wader names the 20
        places with the most water, and of the others how many there are."""
        return sorted(((item["where"]["x"], item["where"]["y"],
                        item["values"]["water_of_cells"],
                        item["values"]["cells"]) for result in self.no_way()
                       for item in result["findings"] if item["where"]),
                      key=lambda row: (-row[2], *row[:2]))

    def stranded(self):
        """wader names the lowest cell of a loop and the build the first one,
        so a place lies between the cells that the loop can reach."""
        for x, y, cells, turning in self.lost()[:12]:
            far = (turning - 1) * self.size
            yield [("{}", (x - far, x + far)), ("{}", (y - far, y + far)),
                   cells, turning]

    def reaches(self):
        rows = np.array(self.rows("reach_id, drainage_area, length, slope, "
                                  "width, bank_height", "reaches"))
        cuts = np.array(self.rows("reach_id, cut_depth", "channel_cells"))
        area = rows[:, 1] / 1e6
        for power in range(-6, 8):
            low, high = 10.0 ** power, 10.0 ** (power + 1)
            here = rows[(area >= low) & (area < high)]
            if len(here):
                own = cuts[np.isin(cuts[:, 0], here[:, 0]), 1]
                yield [("{} to {}", low, high), len(here),
                       here[:, 2].sum() / 1000, *map(three, here[:, 3:].T),
                       three(own)]

    # ------------------------- the drop test ---------------------------
    def below(self):
        """For each cell of the basin the row and the column of the one to
        which its water runs, -1 where that one is not in the basin. A code is
        a power of two, by the eighths of a turn clockwise from east."""
        codes = self.terrain["flow_direction"][:]
        runs = self.inside & (codes > 0)
        found = np.full((*codes.shape, 2), -1)
        turn = np.log2(codes[runs].astype("float64")) * np.pi / 4
        cells = np.argwhere(runs)
        to = cells + np.rint([np.sin(turn), np.cos(turn)]).astype(int).T
        there = ((to >= 0) & (to < codes.shape)).all(axis=1)
        there[there] = self.inside[tuple(to[there].T)]
        found[tuple(cells[there].T)] = to[there]
        return found

    def drained(self, below):
        """The land that drains through each cell of the basin, m2: every cell
        gives what it has to the next one, once all has come that comes to
        it."""
        land, comes = self.inside.astype("int64"), np.zeros(
            self.inside.shape, int)
        np.add.at(comes, tuple(below[below[..., 0] >= 0].T), 1)
        ready = np.argwhere(self.inside & (comes == 0))
        while len(ready):
            to = below[tuple(ready.T)]
            runs = to[:, 0] >= 0
            np.add.at(land, tuple(to[runs].T), land[tuple(ready[runs].T)])
            np.subtract.at(comes, tuple(to[runs].T), 1)
            to = np.unique(to[runs], axis=0)
            ready = to[comes[tuple(to.T)] == 0]
        return land * self.size ** 2

    def falls(self, channels, below):
        """How far each stream of order 1 falls, and each of a higher order,
        m. The network is taken apart from its heads on. What lies between a
        head and the next place where two channels meet has order 1. Without
        it the network has other heads, and what begins at those has order 2,
        and so on. A stream that meets no other one leaves the basin, and how
        far it falls is not known."""
        filled = "elevation_routing" in self.terrain.variables
        ground = self.terrain["elevation" + "_routing" * filled][:].astype(
            "float64")
        left, found = channels.copy(), []
        while left.any():
            to = below[left]
            to = to[to[:, 0] >= 0]
            comes = np.zeros(left.shape, int)
            np.add.at(comes, tuple(to.T), 1)
            found.append([])
            for head in map(tuple, np.argwhere(left & (comes == 0))):
                cell = head
                while cell[0] >= 0 and channels[cell] and comes[cell] < 2:
                    left[cell] = False
                    cell = tuple(below[cell])
                if cell[0] >= 0 and channels[cell]:
                    found[-1].append(ground[head] - ground[cell])
        return found[0], sum(found[1:], [])

    def tried(self):
        """The area of the case, m2, with the falls of its own streams, and
        the same for the other areas on the page: 1, 1.5, 2, 3, 5 and 7 times
        a power of ten from five cells on, until a group has fewer than five
        streams. None in their place where the channels of the case are not
        the cells through which its area drains."""
        if self.test is None:
            below = self.below()
            land = self.drained(below)
            own = np.zeros_like(self.inside)
            for row, col in self.rows("row, col", "channel_cells"):
                own[row, col] = True
            area, others = self.given("routing.channel_area_m2"), []
            for tenths in (step * 10 ** power for power in range(12)
                           for step in (10, 15, 20, 30, 50, 70)):
                if tenths / 10 >= FIVE * self.size ** 2:
                    falls = self.falls(land >= tenths / 10, below)
                    if min(map(len, falls)) < FIVE:
                        break
                    others.append((tenths / 10, *falls))
            self.test = (area, *self.falls(own, below)), others if (
                own == (land >= area)).all() else None
        return self.test

    def drops(self):
        own, others = self.tried()
        rows = {} if others is None else {row[0]: row for row in others}
        for area, ones, more in sorted({**rows, own[0]: own}.values()
                                       ) if rows else ():
            lacks = min(len(ones), len(more)) < FIVE
            yield [("{}" + " (this case)" * (area == own[0]), area / 1e6),
                   len(ones), len(more), *(
                       np.mean(group) if group else NONE
                       for group in (ones, more)),
                   *([NONE, "too few streams"] if lacks else [
                       student(ones, more),
                       "yes" if passed(ones, more) else "no"])]

    def suggested(self):
        """The place among the other areas that parts those that fail, before
        it, from those that pass, with the fewest on the wrong side; the last
        such place."""
        good = [passed(*falls) for _, *falls in self.tried()[1]]
        wrong = [good[:i].count(True) + good[i:].count(False)
                 for i in range(len(good) + 1)]
        return max(i for i, number in enumerate(wrong)
                   if number == min(wrong)), good

    def out_of_place(self):
        """Whether the area of the case does not go with that place: it
        passes though it is smaller, or fails though it is not."""
        (area, *own), others = self.tried()
        if not others or min(map(len, own)) < FIVE:
            return False
        place = self.suggested()[0]
        return passed(*own) != (
            area > others[-1][0] if place == len(others)
            else area >= others[place][0])

    def of_the_heads(self):
        """The line of the first page on the area at which channels begin."""
        (area, *own), others = self.tried()
        counts = [len(group) for group in own]
        good = min(counts) >= FIVE and passed(*own)
        if min(counts) < FIVE:
            text, *numbers = (
                f"{{}} stream{'' if counts[0] == 1 else 's'} of order 1 and "
                f"{{}} of higher orders at {{}} {SQUARE}, and this report "
                "asks for 5 of each. ", *counts, area / 1e6)
        else:
            text, *numbers = (
                f"|t| {{}} at {{}} {SQUARE}, from {{}} and {{}} streams"
                + (", which says little" * vague(*own) if good
                   else ", so this area does not pass") + ". ",
                abs(student(*own)), area / 1e6, *counts)
        if others is None:
            text += "No other area can be tried, part 3 says why"
        elif not others:
            text += "No area leaves 5 of each"
        else:
            place, those = self.suggested()
            odd = self.out_of_place()
            said, value = (f"any{' other' * (odd and not good)} from {{}} on",
                           others[0]) if place == 0 else (
                "another one, " * (odd and not good) + (
                    "more than {}" if place == len(those)
                    else "not less than {}"),
                others[min(place, len(those) - 1)])
            text += "Suggested: " + said.replace("{}", f"{{}} {SQUARE}") + (
                ", though this area passes too" * (odd and good))
            numbers.append(value[0] / 1e6)
        if min(counts) >= FIVE and not good:
            text += (". Somebody has to say whether a map of the streams "
                     "agrees")
        return ["The area at which channels begin, by the constant drop test",
                "|t| below 2: streams of order 1 drop about as far as others",
                (text, *numbers), GOOD if good else OPEN, "3"]

    def of_the_drops(self):
        """The same in the sentences of part 3."""
        (area, *own), others = self.tried()
        counts = [len(group) for group in own]
        begin = f"The channels of this case begin at {{}} {SQUARE} and make "
        if min(counts) < FIVE:
            yield "network", begin + (
                f"{{}} stream{'' if counts[0] == 1 else 's'} of order 1 and "
                "{} of higher orders, without the one that leaves the basin. "
                "This report goes by the test only with {} of each, so it "
                "cannot say whether this area passes."), \
                area / 1e6, *counts, FIVE
        else:
            ones, more = map(np.mean, own)
            verdict = "So the test has nothing against this area." + (
                " That says little: a difference of more than half of what "
                "the streams of order 1 drop would have passed as well."
                if vague(*own) else "") if passed(*own) else (
                "So this area does not pass. The streams of order 1 drop "
                + ("less than the others, which can mean that channels begin "
                   "too high on the slopes." if ones < more
                   else "further than the others."))
            yield "network", begin + (
                "{} streams of order 1, which drop {} m in the mean, and {} "
                "of higher orders, which drop {} m, without the one that "
                "leaves the basin. The two means are {} m apart, and chance "
                "alone explains a difference of up to {} m here: |t| is {}, "
                "and below 2 the test is passed. ") + verdict, area / 1e6, \
                counts[0], ones, counts[1], more, abs(ones - more), \
                by_chance(*own), abs(student(*own))
        if others is None:
            yield "network", "No other area was tried, and none is suggested."
        elif not others:
            yield "network", ("Other areas were tried from {} cells on, and "
                              "none leaves {} streams of each group."), \
                FIVE, FIVE
        else:
            yield "network", ("The same for other areas, from {} cells on, "
                              "as long as each of the two groups has {} "
                              "streams:"), FIVE, FIVE
            yield from self.of_the_others(area, own, others)
        yield from in_the_record()

    def of_the_others(self, area, own, others):
        """What the report suggests, and which areas do not go with it."""
        place, good = self.suggested()
        areas = [row[0] / 1e6 for row in others]
        low = [value for value, passes in zip(areas[:place], good)
               if passes]
        high = [value for value, passes in zip(areas[place:], good[place:])
                if not passes]

        def listed(values):
            return ", ".join(["{}"] * (len(values) - 1)) + " and " * (
                len(values) > 1) + f"{{}} {SQUARE}"
        but = f" but {listed(high)}" if high else ""
        if place == 0:
            text = (f"The test names no least area. From {{}} {SQUARE} on "
                    f"every one that was tried passes{but}.")
            numbers = [areas[0], *high]
        elif place == len(good):
            text = (f"This report suggests more than {{}} {SQUARE}. Of the "
                    "areas that were tried " + (
                        f"only {listed(low)} pass{'es' * (len(low) == 1)}."
                        if low else "none passes."))
            numbers = [areas[-1], *low]
        else:
            text = (f"This report suggests {{}} {SQUARE} or more. From there "
                    f"on every area that was tried passes{but}, and below it "
                    + (f"only {listed(low)} do{'es' * (len(low) == 1)}."
                       if low else "none does."))
            numbers = [areas[place], *high, *low]
        if self.out_of_place():
            text += (" The area of this case is " + (
                "smaller and passes" if passed(*own)
                else "no smaller and fails") + " all the same.")
        # every area of the table that has a t
        table = {size / 1e6: passed(*falls) for size, *falls in [
            *others, (area, *own)] if min(map(len, falls)) >= FIVE}
        if place and any(table.values()):
            text += (" The suggestion follows a rule of this report: it parts "
                     "best the areas that fail from those that pass. The "
                     "papers, and TauDEM, the program of their first author, "
                     "take the smallest area that passes: here {} "
                     f"{SQUARE}.")
            numbers.append(min(size for size in table if table[size]))
        yield "network", text + (
            f" The test names no upper end: {{}} {SQUARE} is only the "
            "largest area of the table that leaves {} streams of each "
            "group."), *numbers, max(table), FIVE

    def classes(self, name, title):
        """The shares of the classes, from the map that DHSVM reads."""
        section = self.dhsvm[title.upper() if title == "Vegetation"
                             else "SOILS"]
        cells = np.fromfile(self.out / "dhsvm" / "input"
                            / f"{name}_class.bin", "u1").reshape(
                                self.inside.shape)[self.inside]
        numbers, counts = np.unique(cells, return_counts=True)
        for i in np.argsort(-counts, kind="stable"):
            number = numbers[i]
            row = [section[f"{title} Description {number}"][0], counts[i],
                   share(counts[i] / len(cells))]
            if title == "Vegetation":
                row.append(self.stand(number))
            yield [*row, self.origin(name, number)]

    def stand(self, number):
        """How high the plants of a class are, and how much of a cell is
        under its trees. DHSVM has the heights of all layers in one line."""
        own = self.dhsvm["VEGETATION"]
        layers = [layer for layer in ("Overstory", "Understory")
                  if own[f"{layer} Present {number}"][0] == "TRUE"]
        if not layers:
            return "bare ground"
        said, numbers = [], []
        for layer, height in zip(layers, own[f"Height {number}"][0].split(),
                                 strict=True):
            said.append(f"{layer.lower()} of {{}} m")
            numbers.append(float(height))
            if layer == "Overstory":
                said[-1] += " over {}% of a cell"
                numbers.append(100 * float(
                    own[f"Fractional Coverage {number}"][0]))
        return ", ".join(said), *numbers

    def origin(self, name, number):
        """Where the numbers of a class come from, by the manifest."""
        said = [text for part in self.manifest[name]["classes"][number - 1][
            "sources"].values() for text in (
                part.values() if isinstance(part, dict) else [part])]
        ours = sum("not calibrated" in text for text in said)
        if ours == len(said):
            return "defaults of Forktail, not calibrated"
        others = []                     # that somebody named
        for text in said:
            if "not calibrated" not in text and text != "configuration" \
                    and text not in others:
                others.append(text)
        user = f"the user {'took' if others else 'gave'} " \
            + ("the others" if ours else "them")
        if len(others) > 3:
            user += f" from {len(others)} sources: part 9"
        elif others:
            user += " from " + "; ".join(others)
        return ("{} of {} are defaults of Forktail, not calibrated; "
                + user, ours, len(said)) if ours else user

    # -------------------------- the weather ----------------------------
    def places(self):
        """The places of the weather: names, x and y on the map of the case,
        and how to take their numbers out of a variable."""
        nc = self.forcing
        if "station" in nc.dimensions:
            return list(nc["station_name"][:]), nc["x"][:], nc["y"][:], \
                np.s_[...]
        row, col = np.nonzero(nc["needed"][:] == 1)
        x, y = pyproj.Transformer.from_crs(
            nc["crs"].crs_wkt, self.terrain["crs"].crs_wkt,
            always_xy=True).transform(nc["x"][:][col], nc["y"][:][row])
        return [f"cell_{a}_{b}" for a, b in zip(row, col)], x, y, \
            np.s_[..., row, col]

    def of_places(self, name):
        """A variable of the weather as (step, place)."""
        return self.forcing[name][:][self.places()[3]].astype("float64")

    def of_cells(self):
        """The part that each place has in the weather of each cell of the
        basin, (cell, place)."""
        _, x, y, _ = self.places()
        row, col = np.nonzero(self.inside)
        square = (self.x[col][:, None] - x) ** 2 \
            + (self.y[row][:, None] - y) ** 2
        if self.manifest["forcing"]["interpolation"] == "nearest":
            return np.eye(len(x))[square.argmin(axis=1)]
        parts = 1 / square
        return parts / parts.sum(axis=1)[:, None]

    def weights(self):
        """The part that each place has in the mean of the basin."""
        return self.of_cells().mean(axis=0)

    def for_dhsvm(self):
        """The precipitation that DHSVM should have, mm. It counts the
        distance to a place in whole cells and gives the place a weight of one
        byte. What falls there grows or shrinks with the height from there to
        the cell, by the lapse rate of the input, and is never less than
        nothing."""
        area, weather = self.dhsvm["AREA"], self.dhsvm["METEOROLOGY"]
        north, west, size = (float(area[key][0]) for key in (
            "Extreme North", "Extreme West", "Grid Spacing"))
        places = np.array([[float(weather[f"{key} {i}"][0]) for key in (
            "North Coordinate", "East Coordinate", "Elevation")]
            for i in range(1, int(weather["Number of Stations"][0]) + 1)])
        rows, cols = np.nonzero(self.inside)
        far = (rows[:, None] - np.floor((north - places[:, 0]) / size)) ** 2 \
            + (cols[:, None] - np.floor((places[:, 1] - west) / size)) ** 2
        first = np.arange(len(places)) == far.argmin(axis=1)[:, None]
        alone = far.min(axis=1) == 0
        if self.dhsvm["OPTIONS"]["Interpolation"][0] == "NEAREST":
            alone[:] = True
        part = 1 / np.where(far == 0, 1, far)
        part = np.floor(255 * part / part.sum(axis=1, keepdims=True) + 0.5)
        part[alone] = first[alone]
        rate = float(self.dhsvm["CONSTANTS"]["Precipitation Lapse Rate"][0])
        up = self.terrain["elevation"][:][self.inside][:, None] - places[:, 2]
        falls = self.of_places("precipitation").sum(axis=0) \
            * np.maximum(1 + rate * up, 0)
        return ((part * falls).sum(axis=1) / part.sum(axis=1)).mean()

    def starts(self):
        """Where the steps of the weather begin, on the clock of the
        report."""
        return self.forcing["time_bnds"][:][:, 0].astype(
            "int64").astype("datetime64[s]") + self.clock

    def weather(self):
        names, x, y, here = self.places()
        return [list(row) for row in zip(
            names, x, y, self.forcing["elevation"][:][here],
            self.of_places("precipitation").sum(axis=0),
            self.of_places("air_temperature").mean(axis=0))]

    def of_months(self):
        """{month: [precipitation, mean temperature, evapotranspiration]} of
        the basin, and the same for the whole time."""
        month = self.starts().astype("datetime64[M]")
        columns = []
        for name in ("precipitation", "air_temperature",
                     "reference_evapotranspiration"):
            if name in self.forcing.variables:
                values = self.of_places(name) @ self.weights()
                of = np.mean if name == "air_temperature" else np.sum
                columns.append([of(values[month == item])
                                for item in np.unique(month)] + [of(values)])
        return dict(zip([*map(str, np.unique(month)), "All"],
                        map(list, zip(*columns))))

    def months(self):
        return [[name, *row] for name, row in self.of_months().items()]

    def means(self):
        for name in ("air_temperature", "wind_speed", "relative_humidity",
                     "shortwave", "longwave"):
            mean = self.of_places(name).mean(axis=0)
            yield [name.replace("_", " "), mean.min(), mean.max(),
                   self.forcing[name].units]

    def sky(self):
        """{name of a place: the sunlight at the top of the atmosphere there
        in each step, W/m2}. The sun is the one of NOAA's solar calculator,
        taken every minute."""
        if self.above is None:
            names, x, y, _ = self.places()
            lon, lat = pyproj.Transformer.from_crs(
                self.terrain["crs"].crs_wkt, "EPSG:4326",
                always_xy=True).transform(x, y)
            bounds = self.forcing["time_bnds"][:].astype("int64")
            when = bounds[:, :1] + np.arange(30, bounds[0, 1] - bounds[0, 0],
                                             60)
            height, near = sun(when.astype("float64"))
            self.above = {
                name: (1361 * near * np.maximum(height(a, b), 0)).mean(axis=1)
                for name, a, b in zip(names, lat, lon)}
        return self.above

    def light(self):
        """The largest share, over the places, of records with more sunlight
        than reaches the top of the atmosphere, and the name of the place.
        Forktail follows the sun in another way, and the two differ by less
        than 0.1%. A record that is as near to the top may count or not, so
        there are two more shares: without those records and with all of
        them."""
        found = {}
        for (name, sky), light in zip(self.sky().items(),
                                      self.of_places("shortwave").T):
            lit = light > 10
            found[name] = [float((light[lit] > part * sky[lit]).mean())
                           if lit.any() else 0.0
                           for part in (1, 1.001, 0.999)]
        worst = max(found, key=found.get)
        return *found[worst], worst if len(found) > 1 else ""

    def days(self):
        """The length of the weather."""
        bounds = self.forcing["time_bnds"][:].astype("int64")
        return (bounds[-1, 1] - bounds[0, 0]) / 86400

    def unlikely(self):
        """{a variable: the number of places where its mean over the whole
        time is not one of MEANS}."""
        found = {}
        for name, (low, high) in MEANS.items():
            mean = self.of_places(name).mean(axis=0)
            if name == "shortwave":
                mean = mean / [sky.mean() for sky in self.sky().values()]
            elif name == "precipitation":
                if self.days() < RAIN_DAYS:
                    continue
                mean = mean * len(self.starts()) / self.days() * 365.25
            off = int(((mean < low) | (mean > high)).sum())
            if off:
                found[name] = off
        return found

    # --------------------------- wader ---------------------------------
    def findings(self):
        """{rule: (errors, warnings)} that wader has."""
        return {result["rule"]["id"]: tuple(
            sum(item["severity"] == kind for item in result["findings"])
            for kind in ("error", "warning"))
            for result in self.wader["results"]} if self.wader else {}

    def rules(self):
        for result in self.wader["results"] if self.wader else ():
            rule = result["rule"]
            yield [rule["id"], rule["title"], self.outcome(result),
                   self.inner(result["summary"])]

    def outcome(self, result):
        return counted(*self.findings()[result["rule"]["id"]]) \
            or OUTCOMES.get(result["outcome"], "not evaluated")

    def inner(self, text):
        """A message without the folders above that of the configuration. Of
        an output that does not lie in there the page has the end."""
        here, out = self.path.parent.resolve(), self.out.resolve()
        if here not in out.parents:
            text = text.replace(f"{out.parent}/", "\N{HORIZONTAL ELLIPSIS}/")
        return text.replace(f"{here}/", "./")

    def beside_the_known(self):
        """{rule: (errors and warnings that the configuration does not list,
        those that it lists and that did not come)}. Where wader says other
        words of a rule than the configuration, neither is the other."""
        made, found = {}, self.findings()
        said = {result["rule"]["id"]: result["summary"].split()
                for result in self.wader["results"]} if self.wader else {}
        for rule in [*found, *(set(self.known) - set(found))]:
            here, item = found.get(rule, (0, 0)), self.known.get(rule)
            listed = listing(item) if item else (0, 0)
            if item and said.get(rule) != item["says"].split():
                made[rule] = here, listed
            else:
                made[rule] = tuple(tuple(max(a - b, 0) for a, b in zip(*pair))
                                   for pair in ((here, listed),
                                                (listed, here)))
        return made

    def unexpected(self):
        for result in self.wader["results"] if self.wader else ():
            rule = result["rule"]
            more, _ = self.beside_the_known()[rule["id"]]
            if any(more):
                said = [self.inner(item["message"]) for item in sorted(
                    result["findings"], key=lambda item: item["severity"])
                    if item["severity"] in ("error", "warning")]
                yield [rule["id"], rule["title"], counted(*more), "\n".join(
                    [self.inner(result["summary"])] + said[:5]
                    + [f"and {len(said) - 5} more"] * (len(said) > 5))]

    def missed(self):
        told = {result["rule"]["id"]: result for result
                in (self.wader or {"results": ()})["results"]}
        for rule, item in self.known.items():
            _, fewer = self.beside_the_known()[rule]
            if any(fewer):
                now = told.get(rule)
                yield [rule, f"{counted(*listing(item))}: {item['says']}",
                       f"{self.outcome(now)}: {self.inner(now['summary'])}"
                       if now else "the answer does not have this rule",
                       item["reason"].rstrip()]

    def expected(self):
        for result in self.wader["results"] if self.wader else ():
            rule, title = result["rule"]["id"], result["rule"]["title"]
            here, item = self.findings()[rule], self.known.get(rule)
            if item and any(here) and item["says"].split() \
                    == result["summary"].split():
                yield [rule, title, f"{counted(*here)}: "
                       + self.inner(result["summary"]),
                       item["reason"].rstrip()]

    # -------------------------- the runs -------------------------------
    def run(self, model):
        """What a run was asked for and what it left, on the clock of the
        report: begin, step, steps asked for and done, when it was written,
        and whether a file of its input is newer."""
        folder = self.out / model
        if model == "dhsvm":
            said = self.dhsvm["TIME"]
            step = np.timedelta64(round(float(said["Time Step"][0]) * 3600),
                                  "s")
            begin, last = (moments([said[key][0]], "%m/%d/%Y-%H:%M")[0]
                           for key in ("Model Start", "Model End"))
            asked = int((last - begin) / step) + 1
            done = len(streamflow(folder / "output" / "Streamflow.Only")[0])
            output = folder / "output" / "Mass.Final.Balance"
        else:
            text = re.sub(r"#.*", "", (folder / "control.txt").read_text())
            begin, end = (moments([re.search(
                rf"(?m)^{key}=(\d+)", text)[1]], "%Y%m%d%H%M")[0]
                + self.clock for key in ("TIME_BEGIN", "TIME_END"))
            count, unit = re.search(r"(?m)^TIMESTEP=(\d+)([hu])",
                                    text).groups()
            step = int(count) * (HOUR if unit == "h" else HOUR // 60)
            asked = int((end - begin) / step)
            done = len(discharge(folder / "output" / "discharge.csv")[0])
            output = folder / "output" / "results.json"
        made = output.stat().st_mtime
        newer = [path for path in self.input_of(model)
                 if path.stat().st_mtime > made]
        return {"begin": begin, "step": step, "asked": asked, "done": done,
                "written": datetime(1970, 1, 1) + timedelta(
                    seconds=int(made)), "newer": newer}

    def grids_of_the_state(self):
        """How many grids of a state EF5 read when it began, and how many it
        did not find: a line of its log names each."""
        said = re.findall(r"(?m)^(Using )?.*State Grid \S+( not found!)?$", (
            self.out / "ef5" / "ef5.log").read_text())
        return sum(bool(read) for read, _ in said), \
            sum(bool(gone) for _, gone in said)

    def from_what(self, model, begin):
        """With what a run begins."""
        start = self.given(f"models.{model}.start")
        if start in (None, "cold"):
            return "a cold start: no snow" + (
                ", and the soil at its field capacity" if model == "dhsvm"
                else " and empty channels")
        stamp = start.get("stamp")
        time = begin if stamp is None else moments([stamp], (
            "%m.%d.%Y.%H.%M.%S" if model == "dhsvm" else "%Y%m%d_%H%M"))[0] \
            + (0 * HOUR if model == "dhsvm" else self.clock)
        return f"the state of {written(time)}" + (
            "" if time == begin else ", the end of another run, although "
            f"this one begins {written(begin)}")

    def steps(self):
        runs = {model: self.run(model) for model in self.models}

        def row(name, of):
            return [name, *(of(model, run) for model, run in runs.items())]
        yield row("The first step begins", lambda _, r: written(r["begin"]))
        yield row("The last step ends", lambda _, r: written(
            r["begin"] + r["asked"] * r["step"]))
        yield row("Length of a step", lambda _, r: ("{} h",
                                                    r["step"] / HOUR))
        yield row("Steps of the input", lambda _, r: r["asked"])
        yield row("Steps of the output", lambda _, r: r["done"])
        yield row("Came to its end", lambda _, r:
                  "yes" if r["asked"] == r["done"] else "no")
        yield row("Output written", lambda _, r:
                  f"{r['written']:%Y-%m-%d %H:%M} UTC")
        yield row("Input beside what the build wrote", lambda model, _:
                  self.as_built(model))
        yield row("Input that is newer than the output", lambda _, r:
                  "none" if not r["newer"] else None)
        yield row("Begins with", lambda model, r: self.from_what(
            model, r["begin"]))

    def as_built(self, model):
        files, others = self.beside_the_build(model)
        return None if others else (f"none of its {{}} file"
                                    f"{'' if files == 1 else 's'} is changed",
                                    files)

    def of_balance(self):
        """The lines of DHSVM's final balance, {name: mm}."""
        if "dhsvm" not in self.models:
            return {}
        text = (self.out / "dhsvm" / "output"
                / "Mass.Final.Balance").read_text()
        return {" ".join(name.split()): float(value) for name, value
                in re.findall(r"(?m)^ *(\S[^.\n]*?) *\.\.+ *(\S+)$", text)}

    def cells(self):
        """The cells of the basin in the order of DHSVM, along the rows from
        the north: (row, column, the layers of its plants, the layers of its
        soil from the top down). Of a layer of the soil there is how thick it
        is, m, the part of it that no channel takes away, its pores, and what
        DHSVM takes for its moisture at least when it reads a state. A channel
        takes its width times its length, down to its cut, and several in a
        cell are one with their mean width and cut. A cut that is deeper than
        the soil is made 95% of its depth first."""
        if self.ground is None:
            folder, soils = self.out / "dhsvm", self.dhsvm["SOILS"]
            plants, there = self.dhsvm["VEGETATION"], {}
            depth, soil, plant = (
                np.fromfile(folder / "input" / f"{name}.bin", kind).reshape(
                    self.inside.shape) for name, kind in (
                        ("soil_depth", "<f4"), ("soil_class", "u1"),
                        ("vegetation_class", "u1")))
            for col, row, _, *sizes in self.channels("Map", 6):
                there.setdefault((int(row), int(col)), []).append(
                    [float(size) for size in sizes])
            self.ground = []
            for row, col in map(tuple, np.argwhere(self.inside)):
                deep, kind = float(depth[row, col]), plant[row, col]
                zones, pores, dry = (
                    [*map(float, table[f"{name} {number}"][0].split())]
                    for table, name, number in (
                        (plants, "Root Zone Depths", kind),
                        (soils, "Porosity", soil[row, col]),
                        (soils, "Wilting Point", soil[row, col])))
                here = [(long, 0.95 * deep if cut > deep else cut, wide)
                        for long, cut, wide in there.get((row, col), ())]
                bank = sum(long * cut for long, cut, _ in here) / (
                    sum(long for long, *_ in here) or 1)
                land = sum(long * wide for long, _, wide in here) \
                    / self.size ** 2
                layers, top = [], 0
                for thick, hold, least in zip(
                        [*zones, deep - sum(zones)], [*pores, pores[-1]],
                        [dry[-1]] * len(zones) + [0]):
                    gone = min(max(bank - top, 0), thick)
                    layers.append((thick, 1 - gone * land / (thick or 1),
                                   hold, least))
                    top += thick
                self.ground.append((row, col, sum(
                    plants[f"{name} Present {kind}"][0] == "TRUE"
                    for name in ("Overstory", "Understory")), layers))
        return self.ground

    def held(self, when):
        """The water in the basin at the "Start" or the "End" of the run by
        its states, mm: as DHSVM adds it up, one cell after the other in four
        numbers of 4 bytes; the same with 8 bytes for the soil, and for all;
        and what of it the channels take away. None if there is no such
        state."""
        if when in self.water:
            return self.water[when]
        folder = self.out / "dhsvm" / {"Start": "state", "End": "output"}[when]
        said = self.dhsvm["TIME"]
        date = datetime.strptime(said[f"Model {when}"][0], "%m/%d/%Y-%H:%M")
        if when == "End":       # which is where the last step begins
            date += timedelta(hours=float(said["Time Step"][0]))
        paths = [folder / f"{kind}.State.{date:%m.%d.%Y.%H.%M.%S}.bin"
                 for kind in ("Soil", "Snow", "Interception")]
        self.water[when] = None
        if not all(path.is_file() for path in paths):
            return None
        soil, snow, plants = (np.fromfile(path, "<f4").reshape(
            -1, *self.inside.shape) for path in paths)
        four, half = np.float32, len(plants) // 2
        leaves, pack, ground, ponds = [four(0)] * 4
        exact = earth = taken = 0.0
        for row, col, kinds, layers in self.cells():
            for i in range(kinds):
                wet = max(plants[i, row, col], four(0)) \
                    + max(plants[half + i, row, col], four(0))
                leaves += wet
                exact += float(wet)
            pack += snow[2, row, col]
            ponds += soil[-1, row, col]
            exact += float(snow[2, row, col]) + float(soil[-1, row, col])
            moist = soil[:len(layers), row, col]
            for wet, (thick, rest, *_) in zip(
                    begins_with(moist, layers) if when == "Start" else moist,
                    layers):
                ground += four(wet) * four(thick) * four(rest)
                earth += float(wet) * thick * rest
                taken += float(wet) * thick * (1 - rest)
        on_its_way = 0
        if when == "End":       # to the next cell, which is in no state
            head, *_, last = (folder / "Mass.Balance").read_text().splitlines()
            on_its_way = float(last.split()[head.split().index("SatFlow")])
        mean = 1000 / len(self.cells())
        above = sum(map(float, (leaves, pack, ponds)))
        self.water[when] = *(mean * total + 1000 * on_its_way for total in (
            above + float(ground), above + earth, exact + earth)), mean * taken
        return self.water[when]

    def summed(self, when):
        """Which of the first three of held() DHSVM printed, 0, 1 or 2; None
        if it is none of them."""
        name = {"Start": "Initial Storage", "End": "Final Storage"}[when]
        fits = [i for i, total in enumerate(self.held(when)[:3])
                if abs(total - self.of_balance()[name]) <= APART]
        return fits[0] if fits else None

    def off(self, when):
        """How far DHSVM's sum of the water at the "Start" or the "End" of the
        run is off, mm; None if nobody can say."""
        found = self.held(when)
        return found and found[self.summed(when) or 0] - found[2]

    def at_most(self):
        """How far its two sums can be off together, mm: each layer of each
        cell by half of the step to the next number of 4 bytes, where the sum
        ends, and the rest of a cell, which is one number more."""
        layers, count = max(len(cell[-1]) for cell in self.cells()), len(
            self.cells())
        return sum(500 * (layers + 1) * float(np.spacing(np.float32(
            self.of_balance()[name] * count / 1000)))
            for name in ("Initial Storage", "Final Storage"))

    def at_the_start(self):
        """The water of the first state, mm: Initial Storage, and what has to
        be the same, what wader finds in the files less what the channels take
        and with what DHSVM's sum is off. None if wader does not say it."""
        said = {result["rule"]["id"]: result.get("metrics", {})
                for result in self.wader["results"]} if self.wader else {}
        there = {name: value for rule in ("DHSVM-STA-003", "DHSVM-STA-004")
                 for name, value in said.get(rule, {}).items()}
        if not {"soil_water_mm", "snow_water_mm"} <= set(there):
            return None
        return self.of_balance()["Initial Storage"], sum(
            there[f"{part}_water_mm"] for part in (
                "soil", "ground", "snow", "canopy")) \
            - self.held("Start")[-1] + self.off("Start")

    def channels(self, name, columns=None):
        """The rows of one of DHSVM's files of the channels."""
        path = self.dhsvm["ROUTING"][f"Stream {name} File"][0]
        return [line.split()[:columns] for line in (
            self.out / "dhsvm" / path).read_text().splitlines()
            if line.strip() and line[0] != "#"]

    def through_the_channels(self):
        """What runs into the channels, what leaves them at the outlets by
        Streamflow.Only, what leaves them in the first step, which has no
        number there and stands in the first line of Stream.Flow, and how much
        more they hold at the end than at the start, mm; and whether nothing
        is left of all that."""
        folder, held = self.out / "dhsvm", []
        for where in "output", "state":
            path, = (folder / where).glob("Channel.State.*")
            held.append(np.loadtxt(path)[:, 1].sum())
        with open(folder / "output" / "Stream.Flow") as file:
            first = float(file.readline().split()[3])
        out = sum(np.nansum(self.own_flow("dhsvm", reach)[1])
                  for reach in self.ends()[0])
        out, first, more = (volume / self.inside.sum() / self.size ** 2 * 1000
                            for volume in (out, first, held[0] - held[1]))
        into = self.of_balance()["ChannelInt"]
        return into, out, first, more, abs(into - out - first - more) \
            <= max(STAYED[0] * into, STAYED[1])

    def balance(self):
        found = self.of_balance()
        rain = found.get("Precip/Inflow")
        return [[name, "from the air to the snow; below 0 from the snow to "
                 "the air" if name == "SnowVaporFlux" else None, value,
                 100 * value / rain if rain else NONE]
                for name, value in found.items()]

    # -------------------------- the flow -------------------------------
    def ends(self):
        """The reaches that end at an outlet, and the largest of these."""
        return [row[0] for row in self.rows(
            "reach_id", "reaches", "WHERE downstream_id = 0 ORDER BY "
            "reach_id")], self.rows("reach_id", "outlets",
                                    "ORDER BY drainage_area DESC")[0][0]

    def own_flow(self, model, reach):
        """The flow of a reach, or of the outlet for "outlet": where the
        steps begin on the clock of the report, and m3 in each."""
        ends, main = self.ends()
        if model == "ef5":
            times, found = discharge(self.out / "ef5" / "output"
                                     / "discharge.csv")
            step = times[1] - times[0]
            return times - step + self.clock, found[
                "outlet" if reach in ("outlet", main) else f"reach_{reach}"
            ] * step.astype(int)
        times, found = streamflow(self.out / "dhsvm" / "output"
                                  / "Streamflow.Only")
        reach = main if reach == "outlet" else reach
        return times, found[f"outlet_{ends.index(reach) + 1}"
                            if reach in ends else f"reach_{reach}"]

    def pairs(self):
        """What is set beside what: (model, name of the other flow, [(place,
        km2 here and there, limit, the times, both flows)], the begin of the
        run on the clock of the other flow, what the configuration says of
        that flow, or None if it is the one of the other model)."""
        areas = dict(self.rows("reach_id, drainage_area", "reaches"))
        drained = {**areas, "outlet": self.rows(
            "drainage_area", "outlets", "ORDER BY drainage_area DESC")[0][0]}
        made = []
        for flow in self.report.get("flows", ()):
            path = self.path.parent / flow["path"]
            times, theirs = (streamflow if flow["form"] == "dhsvm"
                             else table_of_flow)(path)
            step = np.diff(times).min()
            if flow["form"] == "table":
                theirs = {name: values * step.astype(int)
                          for name, values in theirs.items()}
                times = times - (step if flow["stamp"] == "end" else 0 * HOUR)
            clock = int(flow["utc_offset_hours"]) * HOUR
            for model in self.models[:1] if flow["kind"] == "model" \
                    else self.models:
                places = []
                for point in flow["points"]:
                    own, values = self.own_flow(model, point["reach"])
                    places.append((
                        "the outlet" if point["reach"] == "outlet"
                        else f"reach {point['reach']}",
                        drained[point["reach"]] / 1e6,
                        point.get("drainage_area_km2"),
                        point.get("limit_pct"), *shared(
                            own - self.clock + clock, values, times,
                            theirs[point["column"]])))
                made.append((model, flow["name"], places, self.run(model)[
                    "begin"] - self.clock + clock, flow))
        if len(self.models) == 2:
            area = drained["outlet"] / 1e6
            made.append(("ef5", "DHSVM", [(
                "the outlet", area, area, None, *shared(
                    *self.own_flow("ef5", "outlet"),
                    *self.own_flow("dhsvm", "outlet")))],
                self.run("ef5")["begin"], None))
        return made

    def left_out(self):
        """The time at the start of a run that no comparison has."""
        return int(self.report.get("leave_out_days", 5)) * 24 * HOUR

    def differences(self, begin, times, new, old):
        """How a flow differs from another one after the days at the start."""
        kept = times >= begin + self.left_out()
        times, new, old = times[kept], new[kept], old[kept]
        winter = np.isin(times.astype("datetime64[M]").astype(int) % 12 + 1,
                         WINTER)
        day, where, counts = np.unique(times.astype("datetime64[D]"),
                                       return_inverse=True,
                                       return_counts=True)
        a, b = (np.bincount(where, flow)[counts == counts.max()]
                for flow in (new, old))
        month = times.astype("datetime64[M]")
        years, first = {}, begin.astype("datetime64[M]")
        rest = begin - first            # a year begins on this day and hour
        while first + rest <= times[-1]:
            last = first + np.timedelta64(12, "M")
            here = (times >= first + rest) & (times < last + rest)
            ends = [item.astype("datetime64[s]").item() for item in (
                first + rest, last + rest - np.timedelta64(1, "s"))]
            name = " to ".join(f"{item:%b %Y}" for item in ends) \
                if ends[0].year < ends[1].year else f"{ends[0].year}"
            if here.any():          # a year that both flows have a part of
                years[name] = percent(new[here].sum(), old[here].sum())
            first = last
        return {
            "all": percent(new.sum(), old.sum()),
            "winter": percent(new[winter].sum(), old[winter].sum()),
            "low": percent(np.quantile(a, 0.05), np.quantile(b, 0.05)),
            "high": percent(*(flow[flow >= np.quantile(flow, 0.99)].sum()
                              for flow in (new, old))),
            "nse": 1 - ((a - b) ** 2).sum() / ((b - b.mean()) ** 2).sum(),
            "years": years, "months": {str(item): percent(
                new[month == item].sum(), old[month == item].sum())
                for item in np.unique(month)},
            # the flow of the day that low is for, and that at which high
            # begins, m3/s, of both; and how many steps both have
            "of low": [np.quantile(days, 0.05) / 86400 for days in (a, b)],
            "of high": [np.quantile(flow, 0.99) / (
                np.diff(times).min() / np.timedelta64(1, "s"))
                for flow in (new, old)], "steps": len(times)}

    @staticmethod
    def volumes(found):
        """The differences that a limit holds for: {what the page calls the
        part of the time: %}."""
        return {name: value for name, value in {
            "all": found["all"], **found["years"],
            "November to March": found["winter"]}.items()
            if value is not None}

    @staticmethod
    def furthest(numbers):
        """That of {words behind it: %} which is furthest from 0, by the
        digits of the page, and as the page has it."""
        if not numbers:
            return NONE
        where = max(numbers, key=lambda name: abs(round(numbers[name], 2)))
        return f"{{}} ({where})", numbers[where]

    def compared_with(self):
        """What the first page says of each comparison."""
        for model, name, places, begin, flow in self.pairs():
            volumes, months = {}, {}
            for place, *_, times, new, old in places:
                found = self.differences(begin, times, new, old)
                volumes |= {f"{place}, {part}": value for part, value
                            in self.volumes(found).items()}
                months |= {f"{place}, {month}": value for month, value
                           in found["months"].items() if value is not None}
            limits = [place[3] for place in places]
            given = sorted({limit for limit in limits if limit is not None})
            limit = " to ".join(["{}"] * len(given[:2])) + (
                ", not at each place" if None in limits else "")
            yield [model.upper(), f"{name}, the other model of this case"
                   if flow is None else f"{name}: {flow['source']}"
                   if flow.get("source") else name,
                   "yes, at a gauge" if flow and flow["kind"] == "gauge"
                   else "no, the result of a model", self.furthest(volumes),
                   self.furthest(months), (limit, *dict.fromkeys((
                       given[0], given[-1]))) if given else "none"]

    def flows(self):
        made = {}
        for i, (_, _, places, begin, _) in enumerate(self.pairs(), start=1):
            found = [self.differences(begin, *both)
                     for *_, both in [(p[:4], p[4:]) for p in places]]
            limited = any(place[3] is not None for place in places)
            # each year and each month that one of the places has
            years, months = (list(dict.fromkeys(
                name for one in found for name in one[part]))
                for part in ("years", "months"))
            several = len(years) > 1
            made[f"flow_{i}"] = [[
                name, here, NONE if there is None else there,
                *([NONE if limit is None else limit] if limited
                  else []), signed(one["all"]),
                *(signed(one["years"].get(year)) for year in years
                  if several),
                *(signed(one[key]) for key in ("winter", "low", "high")),
                one["nse"]]
                for (name, here, there, limit, *_), one in zip(places, found)]
            made[f"flow_{i}_months"] = [
                [month, *(signed(one["months"].get(month)) for one in found)]
                for month in months]
        return made

    # --------------------- sources and parameters ----------------------
    def files(self):
        """{name of a data set: (the file that the user gave, its section of
        the configuration)}."""
        found = {name: (self.given(f"{name}.{key}"), self.read[name])
                 for name, key in (("dem", "path"), ("basin", "polygon"))
                 if key in self.read[name]}
        for name, section in (("soil", self.read.get("soil") or {}),
                              ("soil_depth", (self.read.get("soil") or {}
                                              ).get("depth") or {}),
                              ("vegetation",
                               self.read.get("vegetation") or {})):
            if section.get("map") == "file":
                found[name] = section["path"], section
        forcing = self.read.get("forcing") or {}
        for station in forcing.get("stations", ()):
            own = station if {"source", "version", "licence"} & set(station) \
                else forcing            # what holds for all of them
            found[f"forcing_{station['name']}"] = station["path"], own
        return found

    def data(self):
        """A file of the user is read again for its checksum; what was
        fetched is looked for among the downloads that are kept. What several
        files have in common stands with the first of them."""
        files, kept, before = self.files(), self.downloads(), None
        for name, item in self.manifest["sources"].items():
            if name in files:
                path, said = files[name]
                path = self.path.parent / path
                title = said.get("source") or path.name
                yield [name, ("as the one above" if title == before else title)
                       + "\n" + digest(path),
                       said.get("version") or "not stated",
                       said.get("licence") or "not stated"]
                before = title
            elif not item["sha256"]:        # one class for the whole grid
                yield [name, item["title"], NONE, NONE]
            else:
                day = kept.get(item["sha256"], "no day that is known")
                number = len(item["files"])
                fetched = f"Fetched on {day}" + (
                    f", from {number} file{'' if number == 1 else 's'} of the"
                    " server; manifest.json has the checksum of each."
                    if number else ".")
                yield [name, "\n".join([item["title"], item["url"], fetched,
                                        item["sha256"]]),
                       item["version"], item["licence"]]

    def given_flows(self):
        for flow in self.report.get("flows", ()):
            yield [flow["name"], f"{flow.get('source') or 'not stated'}\n"
                   + digest(self.path.parent / flow["path"]),
                   flow.get("version") or NONE,
                   flow.get("licence") or "not stated"]

    def records(self, product="*"):
        """{folder: its record} of each download in the cache. A map of 3DEP
        can be there twice, with a day of the configuration and without. The
        one without serves for the day of its newest file, if it is alone."""
        cache = self.path.parent / (self.given("case.cache_dir") or "cache")
        found = {path.parent: json.loads(path.read_text()) for path
                 in sorted(cache.glob(f"{product}-*/record.json"))}
        day = self.given("dem.as_of") and str(self.given("dem.as_of"))
        requests = [record["request"] for record in found.values()]

        def serves(record):
            asked = record["request"]
            return asked.get("as_of", day) == day or (
                asked["as_of"] is None
                and asked | {"as_of": day} not in requests
                and day == max(file["day"]
                               for file in record["server"].values()))
        return {folder: record for folder, record in found.items()
                if serves(record)}

    def downloads(self):
        """{checksum: day} of what the cache holds. Every file is read again
        for its own; that of a year of AORC is the one of the list of those
        of its pieces for the period."""
        found, years = {}, {}
        begin, end = self.forcing["time_bnds"][:][[0, -1], [0, 1]]
        for folder, record in self.records().items():
            day, asked = record["fetched"][:10], record["request"]
            for name, checksum in record["files"].items():
                if digest(folder / name) != checksum:
                    raise SystemExit(f"{folder / name} has changed")
                found[checksum] = day
            if asked["product"] == "aorc":
                first = np.datetime64(f"{asked['year']}-01-01", "s").astype(
                    int)
                low, high = (first + 3600 * hour for hour in asked["hours"])
                if low <= end and high > begin:
                    years.setdefault((asked["year"], *asked["rows"],
                                      *asked["columns"]), []).append(
                                          (low, checksum, day))
        for pieces in years.values():
            text = "".join(f"{checksum}\n" for _, checksum, _
                           in sorted(pieces))
            found[hashlib.sha256(text.encode()).hexdigest()] = max(
                day for *_, day in pieces)
        return found

    def settings(self):
        for name in self.manifest["parameters"]:
            value, origin = self.given(name), "the user"
            if name == "dem.as_of" and value:       # YAML makes a date of it
                value = str(value)
            if name == "channels.hydraulic_geometry":
                value = value or DEFAULTS[name]
                if isinstance(value, dict):     # curves of the user
                    of, curves = "configuration", (*value["width"],
                                                   *value["depth"])
                else:
                    of, curves = value, CURVES[value]
                    origin = ("Bieger et al. (2015), doi:10.1111/jawr.12282, "
                              "Table 3")
                yield [name, (f"{of}: width = {{}} A^{{}}; bank height = {{}} "
                              "A^{}", *curves), SETTING_UNITS[name], origin]
                continue
            if value is None:
                value, origin = DEFAULTS[name], "a default of Forktail"
            yield [name, value, SETTING_UNITS.get(name, ""), origin]

    def of_class(self, section, number):
        """{key: (value, unit)} of a class in the input of DHSVM."""
        found = {}
        for key, said in self.dhsvm[section].items():
            name, _, last = key.rpartition(" ")
            if last == str(number) and name not in STRUCTURE \
                    and not name.startswith("Number of"):
                found[name] = said
        return found

    def soils(self):
        made = {}
        for i, item in enumerate(self.manifest["soil"]["classes"], start=1):
            own = self.of_class("SOILS", i)
            made[f"soil_{i}"] = [[
                name.replace("_", " "), in_words(own.pop(
                    name.replace("_", " ").title())), unit_of(
                        self.manifest["soil"]["units"][name]), text]
                for name, text in item["sources"].items()]
            if own:
                raise SystemExit(f"the report lacks {', '.join(own)}")
        return made

    def plants(self):
        """The numbers of the vegetation classes. DHSVM has those of both
        layers in one line for some of them."""
        made, layers = {}, ("Overstory", "Understory")
        for i, item in enumerate(self.manifest["vegetation"]["classes"],
                                 start=1):
            own, rows, seen = self.of_class("VEGETATION", i), [], set()
            there = [layer for layer in layers if self.dhsvm["VEGETATION"][
                f"{layer} Present {i}"][0] == "TRUE"]
            for layer in there:
                rows.append([layer])
                texts = iter(item["sources"][layer.lower()].values())
                for name, key in PLANTS.items():
                    if layer == "Understory" and name in OF_THE_OVERSTORY:
                        continue
                    key = key.format(layer)
                    value, unit = own[key]
                    seen.add(key)
                    if key in OF_A_LAYER:
                        value = value.split()[there.index(layer)]
                    rows.append([name, in_words((value, unit)), unit,
                                 next(texts)])
            if there:
                made[f"vegetation_{i}"] = rows
                left = set(own) - seen
                if left:
                    raise SystemExit(f"the report lacks {', '.join(left)}")
        return made

    def constants(self):
        if not self.dhsvm:
            return
        theirs = entries(self.example).get("CONSTANTS", {}) \
            if self.example else None
        for name, (value, remark) in list(
                self.dhsvm["CONSTANTS"].items())[:CONSTANTS]:
            said = None
            if theirs is not None:
                other = next((v for key, (v, _) in theirs.items()
                              if key.lower() == name.lower()), None)
                said = ("none; there DHSVM takes {} by itself",
                        DHSVMS_OWN[name]) if other is None else "the same" \
                    if float(other) == float(value) else float(other)
            yield [name, float(value), remark, said]

    def fixed(self):
        """The numbers that Forktail writes in every case. That of the
        sealed part stands with each class."""
        if not self.dhsvm:
            return
        theirs = entries(self.example) if self.example else {}

        def row(name, own, remark, others):
            """The numbers of all classes, each once. The example has the
            same if all of its numbers are."""
            own, others = ([*dict.fromkeys(map(float, values))]
                           for values in (own, others))
            return [name, (" ".join(["{}"] * len(own)), *own), remark,
                    None if not others else "the same" if own == others
                    else (" ".join(["{}"] * len(others)), *others)]

        def sealed(section):
            return [value for key, (value, _) in section.items()
                    if key.startswith("Impervious Fraction ")]
        yield row("Impervious Fraction", sealed(self.dhsvm["VEGETATION"]),
                  None, sealed(theirs.get("VEGETATION", {})))
        for name in FIXED:
            value, remark = self.dhsvm["CONSTANTS"][name]
            yield row(name, [value], remark, [
                value for key, (value, _) in theirs.get(
                    "CONSTANTS", {}).items() if key.lower() == name.lower()])

    def on_the_example(self):
        """Whether the middle of the basin lies on the map of PNNL's example,
        which is in zone 10 of UTM."""
        area = {key.lower(): float(value) for key, (value, _) in entries(
            self.example)["AREA"].items() if re.fullmatch(r"[-\d.]+", value)}
        north, west, size, rows, cols = map(area.get, (
            "extreme north", "extreme west", "grid spacing",
            "number of rows", "number of columns"))
        row, col = np.nonzero(self.inside)
        x, y = pyproj.Transformer.from_crs(
            self.terrain["crs"].crs_wkt, "EPSG:32610",
            always_xy=True).transform(self.x[col].mean(), self.y[row].mean())
        return 0 < x - west < cols * size and 0 < north - y < rows * size

    def options(self):
        chosen = {"Gradient": "models.dhsvm.gradient",
                  "Interpolation": "forcing.interpolation",
                  "Variable Light Transmittance":
                      "models.dhsvm.variable_light_transmittance"}
        for name, (value, remark) in self.dhsvm.get("OPTIONS", {}).items():
            key = chosen.get(name)
            yield [name, value, remark, "set by Forktail" if key is None
                   else ("a default of Forktail" if self.given(key) is None
                         else "the user") + f", {key}"]

    def ef5(self):
        """The product of each number and its grid, as EF5 makes it."""
        if "ef5" not in self.models:
            return
        text = (self.out / "ef5" / "control.txt").read_text()
        lines = [line for part in re.findall(
            r"(?ms)^\[(?:Crest|KW|Snow17)ParamSet.*?\](.*?)(?=^\[|\Z)", text)
            for line in part.splitlines() if "=" in line.partition("#")[0]]
        said = {}
        for line in lines:
            key, value, remark = re.match(
                r"(\w+)=(\S+)\s*(?:#\s*(.*))?$", line).groups()
            said[key] = value, remark or ""
        channel = np.zeros_like(self.inside)
        for row, col in self.rows("row, col", "channel_cells"):
            channel[row, col] = True
        for key, (value, remark) in said.items():
            if key == "GAUGE" or key.endswith("_GRID"):
                continue
            values = np.array([float(value)])
            grid, how = said.get(f"{key}_GRID", (None, ""))
            if grid:
                with rasterio.open(self.out / "ef5" / grid) as file:
                    values = values * file.read(1).astype("float64")[
                        channel if key == "ALPHA" else self.inside]
            each, cells = np.unique(values, return_counts=True)
            meaning, _, origin = remark.partition("; ")
            origin = how.partition("; ")[2] or how or origin
            yield [key, three(values) if len(each) != 2 else (
                "{} in {} cells, {} in {} cells", each[0], cells[0],
                each[1], cells[1]), meaning,
                "the user" if origin == "configuration" else origin]

    def software(self):
        own = self.name_then()
        yield [own if own == "forktail" else
               f"{own}, as Forktail was called then", self.forktail(own)]
        yield ["python", platform.python_version()]
        yield ["gdal", rasterio.__gdal_version__]
        for name in ("numpy", "rasterio", "netCDF4", "geopandas"):
            yield [name, version(name)]
        if self.given("routing.engine") == "grass":
            done = subprocess.run(["grass", "--config", "version"],
                                  capture_output=True, text=True)
            yield ["routing", f"GRASS {done.stdout.strip()}"]
        else:
            yield ["routing", f"pyflwdir {version('pyflwdir')}"]
        for model in self.models:
            yield [f"{model.upper()}, the one that the input is written for",
                   PROGRAMS[model]]
        if "ef5" in self.models:
            number, day = (re.search(rf"{said} *(\S+)", (
                self.out / "ef5" / "ef5.log").read_text())[1]
                for said in ("Version", "Last modified date:"))
            yield ["EF5, the one that ran, by its log", f"{number} of {day}"]
        if self.wader:
            rules = {item["rule"]["id"] for item in self.wader["results"]}
            pin = re.search(r"(?m)^WADER_COMMIT=(\w{7})", PINS.read_text())[1]
            yield ["wader, whose answer is in part 5",
                   f"{PROGRAMS['wader']}, {self.wader['wader_version']}. The "
                   "answer does not name the commit; its rules have the "
                   f"numbers of the {len(rules)} at commit {pin}"]

    def name_then(self):
        """What the package and its command were called when it made the case:
        casewright until January 1, 2027."""
        return next(name for name in ("casewright", "forktail")
                    if name in self.manifest["software"])

    def forktail(self, own):
        """The code that made the case: its version, by the first line of the
        input, and its commit, by the manifest. That has to be one of this
        repository, and one that was pushed if the manifest says so."""
        number = re.search(rf"(?i)written by {own} (\S+?)\.?\n",
                           self.first_line())[1]
        known = self.manifest["software"].get(f"{own}_commit")
        if not known:
            return (f"{PROGRAMS[own]}, {number}. manifest.json does not name "
                    "the commit")
        there = subprocess.run(
            ["git", "-C", HERE, "branch", "--remotes", "--contains",
             known["id"]], capture_output=True)
        if there.returncode:
            return "a commit that is not here"
        name = known["id"]                      # or the tag of a release
        code = (name if name[0] == "v" else name[:7]) + (
            " and changes that are in no commit" * bool(known["changed"]))
        if not known.get("public", True):       # older ones do not say it
            return (f"commit {code}, {number}. It is not known to be in "
                    f"{PROGRAMS[own]}: it can be one of a fork, or "
                    "somebody's own")
        return f"{PROGRAMS[own]} at {code}, {number}" \
            if there.stdout else "a commit that nobody has pushed"

    def first_line(self):
        folder = self.out / self.models[0]
        with open(folder / ("INPUT" if self.models[0] == "dhsvm"
                            else "control.txt")) as file:
            return file.readline()

    # -------------------------- once again -----------------------------
    def before(self):
        """The runs that left the states from which the models start: {the
        folder of such a case: [(model, the folder of its state as the
        configuration names it)]}."""
        found = {}
        for model in self.models:
            begin = self.given(f"models.{model}.start")
            if isinstance(begin, dict):
                states = Path(os.path.normpath(self.path.parent
                                               / begin["folder"]))
                case = next(place for place in states.parents
                            if (place / "build.yaml").is_file())
                found.setdefault(case, []).append((model, begin["folder"]))
        return found

    def commands(self):
        """What has to be typed, one list of lines for each run before this
        one and one for this one, which is asked about and gets a report.
        Each line is a list of words, as a shell has them."""
        def typed(config, folder, models, answer=None, new="", name=None):
            config, folder, new = (
                os.path.join(".", name) if name.startswith("-") else name
                for name in (config, folder, new))
            yield [self.name_then(), "build", config]
            if new and "dhsvm" in models:
                yield ["mkdir", "-p", new]
            for model in models:
                yield ["cd", f"{folder}/{model}"]
                if answer and model == "dhsvm":
                    yield ["wader", "check", "dhsvm", "INPUT", "--json", ">",
                           answer]
                yield {"dhsvm": ["DHSVM", "INPUT"], "ef5": [
                    "ef5", "control.txt", ">", "ef5.log"]}[model]
                yield ["cd", "-"]
            if name:
                yield ["mv", folder, name]
            if answer:
                yield [self.name_then(), "report", config]
        case, out, asked = (Path(os.path.abspath(self.path.parent / name))
                            for name in ("", self.out, self.report["wader"]))
        # nobody knows which way leads back into this folder from another one
        answer = os.path.relpath(asked, out / "dhsvm") \
            if out.is_relative_to(case) else f"$OLDPWD/{self.report['wader']}"
        # the folder is there if it is one above this case or its input
        new = "" if any(place.is_relative_to(asked.parent) for place in (
            case, out / "dhsvm")) else os.path.dirname(self.report["wader"])
        return [*([*typed(f"before_{self.path.name}", own, [
            model for model, _ in states], name=name)]
            for (case, states), (own, _, name)
            in zip(self.before().items(), self.where_they_were())),
            [*typed(self.path.name, self.given("case.output_dir"),
                    self.models, answer, new)]]

    def where_they_were(self):
        """For each run before this one the folder that its configuration
        gives to its output; where that configuration has to lie, seen from
        that of this case, so that its output is where this one looks for it,
        or None where a page cannot tell; and the name that the output needs
        for that, or None."""
        for case, states in self.before().items():
            own = os.path.normpath(yaml.safe_load(
                (case / "build.yaml").read_text())["case"]["output_dir"])
            if os.path.isabs(own) or any(
                    Path(name).is_absolute() for _, name in states):
                yield own, None, None
                continue
            seen = os.path.relpath(case, self.path.parent)
            above, name = os.path.split(seen)
            if f"/{seen}".endswith(f"/{own}"):
                above = os.path.normpath(f"/{seen}"[1:-len(own)] or ".")
                yield own, above, None
                continue
            up = os.path.dirname(own)
            if up and f"/{above}".endswith(f"/{up}"):
                above, name = f"/{above}"[1:-len(up)], f"{up}/{name}"
            yield own, os.path.normpath(above or "."), name

    def results(self):
        """The files that come out again, of a case that has run."""
        for name in ("build.sha256", "dhsvm/output/Streamflow.Only",
                     "dhsvm/output/Mass.Final.Balance",
                     "ef5/output/discharge.csv"):
            if name.split("/")[0] in ("build.sha256", *self.models):
                yield [f"{self.given('case.output_dir')}/{name}",
                       digest(self.out / name)]

    def of_what_is_there_first(self):
        """How many files the configuration names, and in which folder they
        lie; and how many the models read. This program knows no case with
        its files in more than one folder."""
        names = files_in({key: value for key, value in self.read.items()
                          if key != "report"}) + files_in(self.report)
        (folder,), number = {name.split("/")[0] for name in names}, len(names)
        what, were, these = ("file", "it was", "this file") if number == 1 \
            else ("files", "they were", "all of these files")
        yield "again", (
            f"The configuration at the end of this part names {{}} {what}, "
            f"which this report does not have. How {were} made") + (
            ", in the words of the user (report.preparation):"
            if self.report.get("preparation") else
            " the configuration does not say (report.preparation)."), number
        yield "again", (
            "For the commands below, save that configuration as "
            f"{self.path.name}, with {these} in the folder {folder} beside "
            "it.")
        cache = self.given("case.cache_dir")
        if cache:
            if os.path.isabs(cache):    # who made the case is no part of it
                cache = f"…/{Path(cache).name}"
            yield "again", (f"What it downloads it keeps in {cache} "
                            "(case.cache_dir), and any other folder does as "
                            "well.")
        if self.given("dem.map") == "3dep" and not self.given("dem.as_of"):
            day = self.manifest["sources"]["dem"]["version"][-10:]
            yield "again", (
                "The elevation map was the newest when it was fetched. With "
                f"as_of: {day} under dem a build takes the same one again, "
                "also when there is a newer one.")
        yield "again", (
            "the report says the same but for the times of the build"
            + ", of the downloads" * any(
                "retrieved" in item and item["retrieved"] != ""
                for item in self.manifest["sources"].values())
            + " and of the runs. "
            "The first file is the list of the checksums of all {} files that "
            "the models read" + ", the states at the start among them"
            * bool(self.before()) + ". The others are the output that parts "
            "6 and 7 are about."), len(
            (self.out / "build.sha256").read_text().splitlines())

    def of_the_runs_before(self):
        """That they come first, and where the configuration of each has to
        lie. What is one value there and a section here is named as well, and
        what it needs beside it, and what the page does not tell."""
        this, other = self.path.name, f"before_{self.path.name}"

        def shown(names):
            """Folders in a sentence: of an absolute one the page has the
            last."""
            return " and ".join(
                f"\N{HORIZONTAL ELLIPSIS}/{Path(name).name}"
                if Path(name).is_absolute() else name for name in names)
        for (case, states), (folder, there, name) in zip(
                self.before().items(), self.where_they_were()):
            one = len(states) == 1
            names = [name for _, name in states]
            yield "again", (
                " and ".join(model.upper() for model, _ in states)
                + (" starts from the state" if one else
                   " start from the states")
                + f" that another run left at its end, in {shown(names)}. "
                "That run comes first.")
            own = yaml.safe_load((case / "build.yaml").read_text())
            short = [f"models.{key}.start" for key, part
                     in own["models"].items() if key in dict(states)
                     and isinstance(part["start"], str)]
            if short:
                begin = self.given(short[0])
                yield "again", " and ".join(short) + (
                    " is one line there" if len(short) == 1
                    else " are one line each there") + (
                    f", in the place of {' and '.join(begin)}, which "
                    f"{this} has below ") + (
                    "it." if len(short) == 1 else "them.")
            (given,) = {name.split("/")[0] for name in files_in(own)}
            yield "again", f"Save {other} " + (
                f"beside {this}. " if there == "." else (
                    "in a folder of its own" if there is None else
                    f"in {there}, seen from the folder of {this}")
                + f". It looks for its files from there, so {given} has to "
                "be there too, as a copy or a link. ")
            first = [part["start"]["folder"] for part in own["models"].values()
                     if isinstance(part["start"], dict)]
            if first:
                yield "again", (
                    f"That run starts from a state too, the one in {first[0]},"
                    f" seen from the folder of {other}. This page does not "
                    "tell how to make that one.")
            if there is None:
                left = {"dhsvm": "dhsvm/output", "ef5": "ef5/states"}
                yield "again", (
                    f"The commands leave the state{'s' * (not one)} in "
                    + " and ".join(f"{shown([folder])}/{left[model]}"
                                   for model, _ in states)
                    + f", seen from that folder. {this} looks for "
                    f"{'it' if one else 'them'} in {shown(names)}, so write "
                    f"the {'place where it is' if one else 'places where '}"
                    f"{'' if one else 'they are'} now into {this}, as "
                    + " and ".join(f"models.{model}.start.folder"
                                   for model, _ in states) + ".")
            if name:
                yield "again", (
                    f"If there is a folder {name} already, from an earlier "
                    "time, move it away as well: mv would put the new output "
                    f"into it, and {this} would start from the old state"
                    f"{'s' * (not one)}.")
            yield "again", (
                f"The commands, in the folder of {other} and in this order"
                + ". The last one gives the output the name under which "
                f"{this} looks for it" * bool(name) + ":")

    # ------------------------- the first page --------------------------
    def polygon(self):
        """The cells whose middle is in the polygon of the user, and how many
        there are with those beyond the edge of the case."""
        table = pyogrio.read_dataframe(self.path.parent
                                       / self.given("basin.polygon"))
        shape = table.to_crs(self.terrain["crs"].crs_wkt).union_all()
        shapely.prepare(shape)
        west, south, east, north = shape.bounds
        far = [first + self.size * np.arange(
            np.floor((least - first) / self.size),
            np.ceil((most - first) / self.size) + 1) for first, least, most
            in ((self.x[0], west, east), (self.y[0], south, north))]
        return shapely.contains_xy(shape, *np.meshgrid(self.x, self.y)), \
            shapely.contains_xy(shape, *np.meshgrid(*far)).sum()

    def overlap(self):
        """Of the land in the basin or in the polygon the part in both."""
        cells, every = self.polygon()
        both = (cells & self.inside).sum()
        return both / (every + self.inside.sum() - both)

    def tiles(self):
        """How far two tiles of 3DEP are apart in the basin. The cache has the
        cells that both have beside the map: longitude, latitude and m."""
        if self.given("dem.map") != "3dep":
            return
        folder, = (folder for folder, record in self.records("3dep").items()
                   if record["files"]["elevation.tif"]
                   == self.manifest["sources"]["dem"]["sha256"])
        lon, lat, apart = np.load(folder / "seams.npy").T
        x, y = pyproj.Transformer.from_crs(
            4269, self.terrain["crs"].crs_wkt, always_xy=True).transform(
                lon, lat)
        there = {(row, col) for row, col in np.argwhere(self.inside)}
        apart = [abs(m) for m, *place in zip(
            apart, np.floor((self.y[0] - y) / self.size + 0.5),
            np.floor((x - self.x[0]) / self.size + 0.5))
            if tuple(place) in there]
        most, cells = max(apart, default=0), len(apart)
        said = f"at most {{}} m, in {{}} cell{'' if cells == 1 else 's'}"
        if not apart:
            said = "no two tiles meet in it"
        elif most > STEP:
            said = (said.replace(",", ", and {} m in the median,")
                    + ". Somebody has to say whether there is a step in the "
                    "terrain", most, np.median(apart), cells)
        else:
            said = said, most, cells
        yield ["Two tiles of the elevation map fit together in the basin",
               ("at most {} m apart", STEP), said,
               OPEN if most > STEP else GOOD, "2"]

    def checks(self):
        """Those of a case that was built, asked about and run: every line of
        the table on the first page, with its word."""
        def limit(key):
            value = self.given(f"routing.{key}")
            return DEFAULTS[f"routing.{key}"] if value is None else value

        areas = [row[0] for row in self.rows("drainage_area", "outlets",
                                             "ORDER BY drainage_area DESC")]
        _, row, col, *_ = next(self.outlets())
        level = self.levels()
        height = level[row, col] - level[self.inside].min()
        cells, _ = self.polygon()
        lowest = np.argwhere(cells & (level == level[cells].min()))
        away = int(np.abs(lowest - (row, col)).max(axis=1).min())
        overlap, least = self.overlap(), limit("min_overlap")
        edge, *cells_there = self.at_the_edge() or ("",)
        made = [
            ["The basin is the one of the polygon",
             ("at least {}% of the area in both", 100 * least),
             ("{}%", 100 * overlap), word(overlap >= least), "2"],
            ["The basin lies inside the elevation map",
             "no cell of it at the edge",
             (f"it touches the edge with {edge}. Somebody has to say whether "
              "a part of the basin is missing there", *cells_there)
             if edge else "no cell of it is at the edge",
             OPEN if edge else GOOD, "2"], *self.tiles(),
            ["The outlet is the lowest place of the basin", "0 m above it",
             ("{} m", height), word(height <= 0), "2"],
            ["The outlet is where the polygon has its lowest place",
             ("at most {} cells away", limit("max_outlet_distance")),
             f"{away} cell{'' if away == 1 else 's'}",
             word(away <= limit("max_outlet_distance")), "2"],
            ["What leaves the basin elsewhere",
             ("at most {}% of its area", 100 * limit("other_outlets_limit")),
             "there is one outlet" if len(areas) == 1 else None,
             word(sum(areas[1:]) / areas[0]
                  <= limit("other_outlets_limit")), "2"]]
        lost, basin = sum(
            result["metrics"]["share_of_water"]
            * result["metrics"]["basin_cells"]
            for result in self.no_way()), self.inside.sum()
        most = limit("max_stranded_share")
        made.append(["Water that DHSVM leads to no channel",
                     ("at most {}% of the basin", 100 * most) if most
                     else "none",
                     ("{}%, {} of {} cells", 100 * lost / basin, lost, basin)
                     if lost else "none", word(lost / basin <= most), "2"])
        made.append(self.of_the_heads())
        part, least, most, worst = self.light()
        said = "{}%" + (f" at {worst}" if worst and part else "")
        if part > 0.02:         # the build goes on only if it is told to
            said += (". The configuration knows of it, and part 4 has its "
                     "reason" if "DHSVM-CFG-001" in self.known else ". The "
                     "configuration lets the build go on with it and gives "
                     "no reason")
        made += [["The sunlight fits the clock and the place",
                  "at most 2% of its records above the top of the atmosphere",
                  (said, (100 * least, 100 * most)), word(part <= 0.02),
                  "4"],
                 ["The means of the 6 variables of the weather",
                  "in the range that is expected on land", "; ".join(
                      f"not that of the {name.replace('_', ' ')}, at {places} "
                      f"place{'' if places == 1 else 's'}"
                      for name, places in self.unlikely().items())
                  or "all of them", word(not self.unlikely()), "4"]]
        if self.days() < RAIN_DAYS:
            made[-1][2] += (f"; the precipitation of less than {RAIN_DAYS} "
                            "days says nothing")
        changed = differing(self.read, self.now)
        made.append(["The configuration is the one of the build",
                     "no key changed", "none changed" if not changed else
                     f"{len(changed)} key{'' if len(changed) == 1 else 's'} "
                     f"changed: {', '.join(changed)}", word(not changed),
                     "10"])
        return self.in_order([*made, *self.of_wader(), *self.of_the_runs(),
                              *self.of_the_flows()])

    @staticmethod
    def in_order(rows):
        """What is not passed comes first, then what was not done."""
        order = BAD, OPEN, GOOD, OUTCOMES["skip"]
        return sorted(rows, key=lambda row: order.index(row[3]))

    def expected_ones(self):
        """{rule: how many of its errors and warnings the configuration
        lists}, of those that came, and the sums of both."""
        beside = self.beside_the_known()
        came = {rule: [here - more for here, more in zip(both, beside[rule][
            0])] for rule, both in self.findings().items()
            if rule in self.known}
        return came, [sum(each[i] for each in came.values()) for i in (0, 1)]

    def of_wader(self):
        if self.wader is None:
            return
        beside, rules = self.beside_the_known(), len(self.wader["results"])
        came, sums = self.expected_ones()
        for i, (kind, bad, more) in enumerate((
                ("error", BAD, ""),
                ("warning", OPEN, ". Nobody has said why they are "
                 "accepted"))):
            beyond = {rule: here[i] for rule, (here, _) in beside.items()
                      if here[i]}
            total = sum(beyond.values())
            text, *numbers = (
                f"{{}} {kind}{'' if total == 1 else 's'} of "
                f"{', '.join(beyond)}{more}", total) if beyond else (
                "none in {} rules", rules)
            if sums[i]:
                text += (f". {{}} {kind}{'' if sums[i] == 1 else 's'} "
                         f"{'is' if sums[i] == 1 else 'are'} known: "
                         + ", ".join(rule for rule, each in came.items()
                                     if each[i]))
                numbers.append(sums[i])
            yield [f"{kind.capitalize()}s in the input of DHSVM that nobody "
                   "expected", "none that wader finds", (text, *numbers),
                   bad if beyond else GOOD, "5"]
        if self.known:
            others = [rule for rule in self.known if any(beside[rule][1])]
            yield ["The known findings of wader are unchanged",
                   "as many as the configuration lists, in the same words",
                   f"not as listed: {', '.join(others)}" if others else
                   (counted(*sums) + f" of {{}} rule"
                    f"{'' if len(self.known) == 1 else 's'}, as listed",
                    len(self.known)), word(not others), "5"]
        idle = [result["rule"]["id"] for result in self.wader["results"]
                if result["outcome"] not in ("pass", "fail", "skip")]
        if idle:
            yield ["Rules that wader did not evaluate", "none",
                   ", ".join(idle), OPEN, "5"]

    def of_the_runs(self):
        for model, name in (("dhsvm", "DHSVM"), ("ef5", "EF5")):
            if model not in self.models:
                yield [f"{name} came to its end", NONE,
                       f"the case is not for {name}", OUTCOMES["skip"], "6"]
                continue
            run = self.run(model)
            yield [f"The input of {name} is the one that the build wrote",
                   "every file has the checksum of the build",
                   self.as_built(model),
                   word(not self.beside_the_build(model)[1]), "6"]
            yield [f"{name} came to its end",
                   ("the {} steps of the configuration", self.steps_asked()),
                   ("{} of {} steps", run["done"], run["asked"]),
                   word(run["done"] == run["asked"] == self.steps_asked()),
                   "6"]
            yield [f"No input of {name} is newer than its output",
                   "no file that the run cannot have read",
                   None if run["newer"] else "none is newer",
                   word(not run["newer"]), "6"]
            folder = self.out / model / "output"
            _, flows = streamflow(folder / "Streamflow.Only") \
                if model == "dhsvm" else discharge(folder / "discharge.csv")
            below = any((flow < 0).any() for flow in flows.values())
            some = bool(np.nansum(self.own_flow(model, "outlet")[1]))
            yield [f"The flow of {name}", "never below 0, nor always 0",
                   "none is below 0, and water leaves"
                   if some and not below else None, BAD if below else
                   GOOD if some else OPEN, "7"]
            yield from self.of_dhsvm(folder) if model == "dhsvm" \
                else self.of_ef5(folder)

    def steps_asked(self):
        """The steps of the time that the configuration asks for."""
        period = self.read["period"]
        begin, end = (item if isinstance(item, datetime)
                      else datetime.fromisoformat(item)
                      for item in (period["start"], period["end"]))
        return int((end - begin) / timedelta(
            minutes=period["timestep_minutes"]))

    def of_its_rain(self):
        """What DHSVM's sum of the precipitation has more than the case, mm,
        and how much of that its rounding can make."""
        if self.rain is None:
            asked = self.for_dhsvm()
            self.rain = self.of_balance()["Precip/Inflow"] - asked, \
                self.rounds(asked)
        return self.rain

    def rounds(self, rain):
        """How far DHSVM can be off for its rounding if it adds up so much
        precipitation, mm: the sum goes through all cells and then through all
        steps, and half of the step from one number of 4 bytes to the next is
        2^-24 of it at most. If all numbers are the same, the sum is half of
        what it is at the end when they come, in the mean of them all. And the
        balance has three digits."""
        times = len(self.cells()) + self.run("dhsvm")["asked"]
        return rain / 2 * times / 2 ** 24 + 0.0005

    def what_is_left(self):
        """What does not add up in DHSVM's balance without the rounding of its
        sums: `left`, mm, None if nobody can say; `good`, whether that is as
        it has to be, in the three digits that DHSVM writes, None if nobody
        can say that either; `rain`, how far the sum of the precipitation is
        off, None if its rounding does not make so much, and if it is `other`,
        more than the check of it lets pass, and the balance adds up as long
        as nothing is said of it; and `unsure`, by how much that sum can be
        off then."""
        found, off = self.of_balance(), [self.off("Start"), self.off("End")]
        error, rain = found["Mass Error (mm)"], found["Precip/Inflow"]
        limit, (more, can_be) = max(LEAST, MOST * rain), self.of_its_rain()
        other = abs(more) > max(ROUNDED, MOST * (rain - more))
        made = SimpleNamespace(left=None, rain=None, other=other, unsure=0.0)
        size, spread = abs(error), 0.0
        if None in off:
            spread = self.at_most()
        else:
            made.left = error - (off[1] - off[0])
            alone, both = (abs(made.left + part) for part in (0, more))
            if abs(more) <= can_be and not (
                    other and alone <= limit and both > limit):
                made.rain = more
                made.left += more
            size = round(abs(made.left), 3)
        if other and made.rain is None:
            made.unsure = self.rounds(rain)
        spread += made.unsure
        made.good = None if size - spread <= limit < size + spread \
            else size <= limit
        return made

    def of_what_came_in(self):
        """What the check of the precipitation says, and its word."""
        (more, can_be), made = self.of_its_rain(), self.what_is_left()
        rain, left = self.of_balance()["Precip/Inflow"], made.left
        text, numbers = "{} mm, and the case has {} mm", [rain, rain - more]
        if not made.other:
            return (text, *numbers), GOOD
        if abs(more) > can_be:
            return (text, *numbers), BAD
        off_by = "the sum of DHSVM can be off by {} mm"
        if left is not None and made.rain is None:
            return (f"{text}. For its rounding {off_by}, but then {{}} mm of "
                    f"water are {'lost' if left + more < 0 else 'made'}",
                    *numbers, can_be, in_three_digits(left + more)), BAD
        if left is not None and abs(round(left, 3)) <= max(
                ROUNDED, MOST * numbers[1]):
            return (f"{text}; passed only because {off_by} for its rounding, "
                    "and its balance adds up with what the case has", *numbers,
                    can_be), GOOD
        return (f"{text}. For its rounding {off_by}, and its balance does not "
                "tell what came in", *numbers, can_be), OPEN

    def of_what_is_left(self, whole):
        """What the check of it says, and its word, for a balance whose lines
        add up if it is ``whole``."""
        found, made = self.of_balance(), self.what_is_left()
        error, rain = abs(found["Mass Error (mm)"]), found["Precip/Inflow"]
        left, good = made.left, made.good
        size = error if left is None else round(abs(left), 3)
        text, numbers = "{} mm, without any precipitation", [
            error if left is None else in_three_digits(left)]
        if rain:
            text = "{}%, {} mm of {} mm"
            numbers = [of_the_rain(numbers[0], rain), *numbers, rain]
        most = 0 if left is not None else self.at_most()
        if good and size + most + made.unsure > MOST * rain:
            text += "; " + "above 0.1%, and " * (size > MOST * rain > 0) \
                + "passed only because it is not above 0.5 mm"
        if left is None:
            text += (". It has the rounding in it, up to {} mm, and nobody "
                     "can say how much that is: Soil.State of the end is not "
                     "there")
            numbers.append(most)
        else:
            text += "; with the rounding {} mm"
            numbers.append(error)
            if good is None:
                text += (". DHSVM's sum of the precipitation can be off by up "
                         "to {} mm as well, and nobody can say by how much, "
                         "because the case may have another one")
                numbers.append(made.unsure)
        return (text, *numbers) if whole else None, OPEN \
            if whole and good is None else word(good and whole)

    def of_dhsvm(self, folder):
        """What DHSVM says of its water, and how much of it came in."""
        found = self.of_balance()
        rain = found["Precip/Inflow"]
        whole = all(abs(rest) <= ENDS_AT for rest in (
            rain + found["SnowVaporFlux"] - found["Total Inflow"],
            found["ET"] + found["ChannelInt"] + found["RoadInt"]
            - found["Total Outflow"],
            found["Final Storage"] - found["Initial Storage"]
            - found["Storage Change"],
            found["Storage Change"] + found["Total Outflow"]
            - found["Total Inflow"] - found["Mass Error (mm)"]))
        yield ["The mass error of DHSVM, without the rounding of its sums",
               "at most 0.1% of the precipitation or 0.5 mm, whichever is "
               "more", *self.of_what_is_left(whole), "6"]
        said = re.findall(r"(?m)^FINAL MASS BALANCE ERROR: *(.*\S)", (
            folder / "Mass.Final.Balance").read_text())
        yield ["What DHSVM says of its own balance", "no error",
               "; ".join(said) or "none", GOOD if not said else BAD if any(
                   "Negative soil moisture" in line for line in said)
               else OPEN, "6"]
        yield ["DHSVM got the precipitation of the case", "within 0.1% or "
               "0.05 mm, whichever is more, with its change by the elevation",
               *self.of_what_came_in(), "6"]
        into, out, first, more, whole = self.through_the_channels()
        yield ["What runs into the channels of DHSVM leaves them at the "
               "outlet", "within 0.01% or 0.005 mm, whichever is more, but "
               "for the first step and what the channels hold more at the end",
               ("{} mm leave them, and by the balance it is {} mm", out,
                into - first - more), word(whole), "6"]

    def of_ef5(self, folder):
        missing = json.loads((folder / "results.json").read_text())[
            "missingQPE"]
        bad = re.search("Missing|ERROR|WARNING", (
            folder.parent / "ef5.log").read_text())
        yield ["EF5 found the precipitation of every step",
               "none is missing", None if missing else "none is missing",
               word(not missing), "6"]
        yield ["The log of EF5", "no missing file, no error, no warning",
               None if bad else "none", word(not bad), "6"]
        there, gone = self.grids_of_the_state()
        if self.given("models.ef5.start") in (None, "cold"):
            yield ["EF5 began as the configuration says",
                   "cold, without a state", None if there else
                   "it read no state", word(not there), "6"]
        else:
            yield ["EF5 began as the configuration says",
                   "from the state that it names", None if gone or not there
                   else ("it read the {} grids of the state", there),
                   word(there and not gone), "6"]

    def of_the_flows(self):
        flows, limited = self.report.get("flows", ()), False
        for model, name, places, begin, flow in self.pairs():
            run = self.run(model)
            for place, area, _, limit, *both in places:
                if flow is None or limit is None:
                    continue
                limited, found = True, self.differences(begin, *both)
                parts = self.volumes(found)
                text, worst = self.furthest(parts)
                there, whole = found["steps"], run["asked"]
                asked = whole - self.left_out() / run["step"]
                long = whole * run["step"] >= 48 * HOUR
                per = run["step"] / HOUR / (24 if long else 1)
                text = "largest difference " + text.replace("{}", "{}%") \
                    + ", in {} of {} " + ("days" if long else "h")
                if 2 * there < whole:
                    text += ", less than half of the run"
                if there < asked:
                    text += ", for the rest is not in both flows"
                yield [f"The volume of the flow of {model.upper()} beside "
                       f"{name}, {place} ({area:,.2f} {SQUARE})",
                       ("within {}%: all" + ", each year" * (
                           len(found["years"]) > 1) + ", November to March"
                        * ("November to March" in parts), limit),
                       (text + "; daily NSE {}", worst,
                        *(int(10 * steps * per + 1e-6) / 10
                          for steps in (there, whole)), found["nse"]),
                       BAD if abs(worst) > limit else OPEN
                       if 2 * there < whole or there < asked else GOOD, "7"]
        if not limited:
            yield ["The flow beside another run or a gauge", NONE,
                   "it is compared, but without a limit" if flows else
                   "the configuration names none to compare with, "
                   "report.flows", OPEN, "7"]

    # -------------------------- the sentences --------------------------
    def sentences(self):
        """(part, a text with {} for each number, *these numbers)."""
        ground = self.terrain["elevation"][:][self.inside]
        rows, cols = self.inside.shape
        area = next(self.outlets())[-1]
        rain = self.of_months()["All"][0]
        flow = [1000 * np.nansum(self.own_flow(model, "outlet")[1])
                / (area * 1e6) for model in self.models]
        yield "short", f"for a basin of {{}} {SQUARE} at", area
        yield "short", ("on a grid of {} rows and {} columns with cells of "
                        "{} m."), rows, cols, self.size
        yield "short", (
            "In this time {} mm of rain and snow fall on the basin in the "
            "weather of the case. " + "".join(
                f"{name.upper()} begins with "
                f"{self.from_what(name, self.run(name)['begin'])}. "
                for name in self.models) + "The flow at the outlet is "
            + " and ".join(f"{{}} mm with {name.upper()}"
                           for name in self.models) + "."), rain, *flow
        yield from self.of_all_checks()
        yield "basin", (f"The basin has {{}} cells of {{}} m, {{}} {SQUARE}, "
                        "between {} and {} m above sea level."), \
            len(ground), self.size, len(ground) * self.size ** 2 / 1e6, \
            ground.min(), ground.max()
        (*_, height, _), *more = self.outlets()
        deep = height - ground[ground <= height - 0.005]
        if len(deep) and not more:      # else they can be on a way out
            yield "basin", (
                f"{{}} cell{'' if len(deep) == 1 else 's'} of the basin "
                f"lie{'s' if len(deep) == 1 else ''} lower than the outlet, "
                "by up to {} m. They are in hollows of the elevation map, "
                "which the build fills"), len(deep), deep.max()
        yield "basin", (f"The polygon that the user gave has {{}} {SQUARE} in "
                        "cells of the grid: a cell counts if its middle lies "
                        "in the polygon. {}% of the land that lies in one of "
                        "the two lies in both."), \
            self.polygon()[1] * self.size ** 2 / 1e6, 100 * self.overlap()
        edge = self.at_the_edge()
        if edge:
            yield "basin", ("The basin touches the edge of the elevation map "
                            f"with {edge[0]}. There its border is that edge "
                            "and not a divide"), *edge[1:]
        (count, length), = self.rows("count(*), sum(length)", "reaches")
        cuts = [cut for cut, in self.rows("cut_depth", "channel_cells")]
        yield "network", (
            f"A channel begins where {{}} {SQUARE} drain through a cell "
            "(routing.channel_area_m2). That gives {} reaches in {} cells, {} "
            "km in all."), self.given("routing.channel_area_m2") / 1e6, \
            count, len(cuts), length / 1000
        yield from self.of_the_drops()
        yield "network", "The cut depth is {} to {} m here:", min(cuts), \
            max(cuts)
        yield from self.of_the_curves()
        yield from self.of_the_classes()
        yield from self.of_the_weather()
        depth = np.fromfile(self.out / "dhsvm" / "input" / "soil_depth.bin",
                            "<f4").reshape(self.inside.shape)[self.inside]
        yield "ground", ("The depth of the soil: {} to {} m, the middle "
                         "value {} m."), depth.min(), depth.max(), \
            np.median(depth)
        yield from self.of_the_rounding()
        yield from self.of_the_water()
        if "ef5" in self.models:
            yield "runs", ("The flow at the outlet is {} mm over the basin "
                           "in the whole run."), flow[-1]
        yield from self.of_the_numbers()
        yield from self.of_what_is_there_first()
        yield from self.of_the_runs_before()
        yield from self.of_low_and_high()
        for one, other, apart in self.together():
            said = f"The curves of {one} and {other} {TOGETHER}"
            day, most, *there = max(apart, key=lambda item: item[1])
            near = sum(item[1] <= self.hidden for item in apart)
            if near < len(apart):
                yield "flow", said + (
                    " on {} of {} days: there they differ by at most {} "
                    f"{CUBIC}/s, {{}}% of the highest day of this figure. "
                    f"They are furthest apart on {day}, by {{}} {CUBIC}/s: "
                    "{} and {}."), near, len(apart), self.hidden, 1, most, \
                    *there
            elif round(most, 3):
                yield "flow", said + (": no day differs by more than {} "
                                      f"{CUBIC}/s."), most
            else:
                yield "flow", said + ": they are the same."

    def of_all_checks(self):
        """What the checks come to, and how much of it was known before."""
        words = [row[3] for row in self.checks()]
        bad, undone = words.count(BAD), words.count(OPEN)
        every = bad + undone + words.count(GOOD)

        def of(number, one, more):
            return one if number == 1 else more
        yield "short", ("{} of {} " + of(every, "check ", "checks ") + of(
            bad, "is", "are") + " not passed." if bad else "Nothing that was "
            "looked at is out of order: {} " + of(every - undone, "check",
                                                  "checks") + " passed."), *(
            (bad, every) if bad else (every - undone,))
        if undone:
            yield "short", "{} " + of(undone, "check was", "checks were") \
                + " not done.", undone
        known = counted(*self.expected_ones()[1])
        if known:
            yield "short", (f"wader finds {known} that the configuration "
                            "knows, with a reason for each rule: part 5.")

    def of_the_curves(self):
        """Whether the curves of a region are drawn for reaches as these."""
        key = "channels.hydraulic_geometry"
        region = self.given(key) or DEFAULTS[key]
        if isinstance(region, dict):
            return
        low, high = DRAINED[region]
        areas = np.array([row[0] for row in self.rows(
            "drainage_area", "reaches")]) / 1e6
        said, numbers, of = [], [low, high], " of the {} reaches here"
        for away, how in (areas < low, "less"), (areas > high, "more"):
            if away.any():
                said.append(f"{{}}{of}, {{}}%, drain {how}")
                numbers += [away.sum(), *([len(areas)] if of else []),
                            100 * away.mean()]
                of = ""
        yield "network", (
            f"measured there and that drain {{}} to {{}} {SQUARE}" + (
                ". " + " and ".join(said) + "; their size goes beyond the "
                "data." if said else ", as all of the reaches here do.")), \
            *numbers

    def of_the_classes(self):
        """How the reaches are another thing in the files of DHSVM."""
        sizes = {row[0]: tuple(map(float, row[1:3]))
                 for row in self.channels("Class")}
        reaches = {str(name): (width, bank) for name, width, bank in
                   self.rows("reach_id, width, bank_height", "reaches")}
        both = np.array([(*sizes[row[4]], *reaches[row[0]])
                         for row in self.channels("Network")])
        wide = 100 * (both[:, 0] / both[:, 2] - 1)
        used = len({row[4] for row in self.channels("Network")})
        yield "network", (
            f"DHSVM reads the reaches in {{}} class{'' if used == 1 else 'es'}"
            ". The bank height of a class is at most {} cm from that of its "
            "reaches. Its width is the mean of theirs, {} to {}% from that "
            "of one of them,"), used, \
            100 * np.abs(both[:, 1] - both[:, 3]).max(), wide.min(), \
            wide.max()

    def of_the_weather(self):
        """Where the weather comes from, and whether the sun can give it."""
        places = len(self.places()[0])
        if "station" in self.forcing.dimensions:
            step = np.diff(self.forcing["time_bnds"][:][0])[0] / 3600
            files = "s, a file for each" if places > 1 else ", in one file"
            yield "ground", (
                f"The weather comes from {{}} place{files}, with a record for "
                "every " + ("hour." if step == 1 else "{} hours.")), places, \
                *([] if step == 1 else [step])
        part, least, most, _ = self.light()
        if part > 0.02:
            yield "ground", (
                "at the worst place {}% of the records with sunlight are more "
                "than reaches the top of the atmosphere at that time, and {}% "
                "are allowed."), (100 * least, 100 * most), 2

    def of_the_rounding(self):
        """What does not add up in DHSVM's balance, and what is left of that
        without the rounding of its sums."""
        found, made = self.of_balance(), self.what_is_left()
        error, rain = found["Mass Error (mm)"], found["Precip/Inflow"]
        left, good, more = made.left, made.good, made.rain

        def of(size):
            """The numbers for so many mm."""
            return [size, *([of_the_rain(size, rain)] if rain else [])]
        part = ", {}% of the precipitation" * bool(rain)
        longer = any(self.held(when) and self.summed(when)
                     for when in ("Start", "End"))
        text = (f"What does not add up is {{}} mm by DHSVM's own balance{part}"
                f". {'I' if longer else 'That number includes a rounding: i'}n"
                " each step DHSVM adds up the water in all {} cells, one after"
                " the other, " + (
                    "and this one has more digits for that than the seven of "
                    "the published DHSVM. " if longer else
                    "in a number of seven digits. "))
        numbers = [*of(abs(error)), len(self.cells())]
        much = "more than 0.1% of the precipitation and more than 0.5 mm"
        less = (error if left is None else left) < 0
        ends = f"this run {'loses' if less else 'makes'} water"
        if made.other and more is not None:
            ends += f", or {'less' if less else 'more'} came in than the " \
                "case has"
        ends += "."
        if left is None:
            yield "runs", text + (
                "This sum can be off at the start and at the end, by up to "
                "{} mm together, and nobody can say by how much it is: "
                "Soil.State of the end is not there." + {
                    None: " So water can be lost here, or none.",
                    False: f" But even without that much, {much} are left: "
                    + ends, True: ""}[good]), *numbers, self.at_most()
            return
        for when, name in ("Start", "Initial Storage"), (
                "End", "Final Storage"):
            if self.summed(when) is None:
                yield "runs", (f"{name} is not the {self.held(when)[0]} mm "
                               "that are in the states")
        yield "runs", text + (
            "This sum is off by {} mm at the start and by {} mm at the end, "
            "and the balance takes the one from the other. "
            + "The precipitation is added up cell by cell too, and that sum "
            "is off by {} mm in the whole run. " * (more is not None
                                                    and rain > 0)
            + f"Added up with more digits, {{}} mm are left{part}." + {
                True: "", False: f" That is {much}. {NO_ROUNDING}: {ends}",
                None: " The precipitation is added up cell by cell too, and "
                "that sum can be off by up to {} mm. Nobody can say by how "
                "much, because the case may have another one. So water can be "
                "lost here, or none."}[good]), \
            *numbers, *((off - TWO_WAYS, off + TWO_WAYS) for off in (
                self.off("Start"), self.off("End"),
                *([more] if more is not None and rain > 0 else []))), \
            *of(in_three_digits(left)), *[made.unsure] * (good is None)

    def of_the_water(self):
        """Two numbers of DHSVM's balance that look like two others, and
        whether the reason that the page gives for that is the right one."""
        there = self.at_the_start()
        if there is not None:
            near = abs(there[0] - there[1]) <= APART
            yield "runs", (
                "Initial Storage is another number than wader finds in the "
                "files of the first state (part 5, DHSVM-STA-003 and "
                "DHSVM-STA-004), and neither is wrong: a channel takes a part "
                "of the soil of its cell away. DHSVM leaves the water of that "
                "part out, and wader counts it. What else lies between the "
                "two is the rounding of DHSVM's sum, {} mm." if near else
                f"another reason for {there} mm of the first water"), *[(
                    self.off("Start") - TWO_WAYS,
                    self.off("Start") + TWO_WAYS)] * near
        into, out, first, more, whole = self.through_the_channels()
        yield "runs", (
            "ChannelInt, {} mm, is what runs into the channels, and what "
            f"leaves them at the outlet{'s' * (len(self.ends()[0]) > 1)} is "
            "{} mm by Streamflow.Only. "
            + ("Between the two lie" if whole else
               "These two numbers do not go together. With")
            + " the flow of the first step, which DHSVM does not write there, "
            "{} mm, and the change of the water in the channels from the "
            "start to the end, {} mm" + ("." if whole else
                                         ", {} mm have to leave.")), \
            into, out, first, more, *[into - first - more] * (not whole)

    def of_the_numbers(self):
        """How many constants are those of PNNL's example, and whether they
        come from another basin."""
        rows = list(self.constants()) if self.example else []
        same = sum(row[3] == "the same" for row in rows)
        dhsvms = sum(isinstance(row[3], tuple) and row[1] == row[3][1]
                     for row in rows)
        others = len(rows) - same - dhsvms
        if dhsvms:
            yield "parameters", " {} " + (
                "is not in that example, and has the value"
                if dhsvms == 1 else
                "are not in that example, and have the values") + \
                " that DHSVM takes by itself there.", dhsvms
        if others:
            yield "parameters", " {} " + (
                "has another value than there." if others == 1 else
                "have other values than there."), others
        if same:
            yield "parameters", (
                "{} of them are the same as in PNNL's example of the Chiwawa, "
                "a river in the Cascades of Washington. " + (
                    "This basin lies on the map of that example"
                    if self.on_the_example() else "This basin lies elsewhere")
                + ", so they"), same

    def of_low_and_high(self):
        """The flows behind two of the measures, for the first place of the
        first comparison."""
        for _, _, places, begin, _ in self.pairs()[:1]:
            name, *_, times, new, old = places[0]
            found = self.differences(begin, times, new, old)
            yield "flow", (
                f"In the first comparison below that day has {{}} {CUBIC}/s "
                f"at {name}, and {{}} {CUBIC}/s in the other flow."), \
                *found["of low"]
            yield "flow", (
                "In the first comparison these are the steps from {} "
                f"{CUBIC}/s on, and from {{}} {CUBIC}/s on in the other "
                "flow."), *found["of high"]

    def together(self):
        """The curves of the figure of the flow that lie on each other: their
        names, and of each day how far they are apart and how high both are,
        m3/s. That is what a hundredth of the highest day hides on nineteen
        of twenty days. The curves are the first flow that is compared at the
        outlet, without the days at the start, and those of the models. Each
        has the days of its own clock."""
        curves, days = [], int(self.report.get("leave_out_days", 5))
        others = [(name, begin, *place[4:]) for _, name, places, begin, flow
                  in self.pairs() if flow
                  for place in places if place[0] == "the outlet"]
        for name, begin, times, _, theirs in others[:1]:
            kept = times >= begin + days * 24 * HOUR
            curves.append((name, times[kept], theirs[kept]))
        curves += [("DHSVM" if model == "dhsvm" else "EF5",
                    *self.own_flow(model, "outlet")) for model in self.models]
        found = []
        for name, times, flow in curves:
            step = (times[1] - times[0]) / HOUR
            day, where, count = np.unique(times.astype("datetime64[D]"),
                                          return_inverse=True,
                                          return_counts=True)
            mean = np.bincount(where, flow) / 86400
            found.append((name, dict(zip(
                day[count == 24 / step], mean[count == 24 / step]))))
        self.hidden = 0.01 * max(
            np.nanmax([*each.values()]) for _, each in found)
        for i, (one, own) in enumerate(found):
            for other, theirs in found[i + 1:]:
                apart = [(day, abs(own[day] - theirs[day]), own[day],
                          theirs[day])
                         for day in sorted(own.keys() & theirs.keys())
                         if not np.isnan(own[day] - theirs[day])]
                if sum(item[1] > self.hidden for item in apart) \
                        <= 0.05 * len(apart):
                    yield one, other, apart


# ------------------------------- numbers -------------------------------
def student(ones, others):
    """Student's t for the means of two groups with one variance, by the
    correlation r of the numbers with the group that they are in:
    r sqrt((n - 2) / (1 - r2))."""
    r = np.corrcoef([*ones, *others], [1] * len(ones) + [0] * len(others))[
        0, 1]
    return r * np.sqrt((len(ones) + len(others) - 2) / (1 - r * r))


def passed(ones, others):
    return bool(abs(student(ones, others)) < PASSES)


def by_chance(ones, others):
    """How far apart the two means can be with such a t."""
    return abs(PASSES * (np.mean(ones) - np.mean(others))
               / student(ones, others))


def vague(ones, others):
    """Whether that is more than half of what the first group drops."""
    return bool(by_chance(ones, others) > np.mean(ones) / 2)


def in_the_record():
    """What the page says of the basins in which the test was tried."""
    def table(name):
        with open(TRIED / f"{name}.csv", encoding="utf-8", newline="") as file:
            return list(csv.DictReader(file))
    basins = [row for row in table("mapped") if row["land"]]
    sizes = [float(row["basin_km2"]) for row in basins]

    def with_fewer_km(of):
        return sum(float(row[f"{of}_km_km2"] or "inf")
                   < float(row["mapped_km_km2"]) for row in basins)
    yield "network", (
        f"The test was tried in {{}} basins of {{}} to {{}} {SQUARE} in the "
        "United States. In {} of them the area that this report suggests "
        "gives fewer kilometres of channel than the USGS has mapped as "
        "streams, and in {} of these the smallest area that passes does so "
        "too."), len(basins), min(sizes), max(sizes), \
        with_fewer_km("least"), with_fewer_km("smallest")
    around = {row["case"]: row["least_km2"] for row in table("basins")
              if row["engine"] == "pyflwdir"}
    shares = [float(row["least_km2"]) / float(around[row["inside"]])
              for row in table("small_basins")
              if float(row["km2"]) <= 4 and row["least_km2"]
              and around[row["inside"]]]
    yield "network", (
        f"for basins of 2 to {{}} {SQUARE} it was "
        + ("a tenth" if round(np.median(shares), 2) == 0.1
           else f"{np.median(shares):.3f}")
        + " of that for the larger ones around them, in the median."), 4


# -------------------------------- words --------------------------------
def in_three_digits(left):
    """What is left of the mass error, mm, in the digits of DHSVM's balance:
    the least and the most that it can be in the page."""
    return tuple(round(abs(left) + room, 3) for room in (-TWO_WAYS, TWO_WAYS))


def of_the_rain(size, rain):
    """So many mm, or two of which it lies between, as % of the rain."""
    return tuple(100 * end / rain for end in size) \
        if isinstance(size, tuple) else 100 * size / rain


def begins_with(moist, layers):
    """The moisture with which DHSVM begins where a state has ``moist``, for
    the ``layers`` of a cell as in Case.cells(). Dry roots get their least.
    What the soil below them cannot hold goes up, from zone to zone as long as
    these are full, and is gone at the top."""
    moist = [max(float(wet), layer[-1]) for wet, layer in zip(moist, layers)]
    for i in reversed(range(len(moist))):
        thick, rest, hold, _ = layers[i]
        if moist[i] < hold:
            break
        more, moist[i] = (moist[i] - hold) * thick * rest, hold
        if i:
            above, part, *_ = layers[i - 1]
            moist[i - 1] += more / (above * part)
    return moist


def sun(seconds):
    """The sine of the height of the sun, as a function of a place in degrees,
    and its radiation as a share of that at the mean distance, at times in
    seconds since 1970, UTC. The equations are those of the solar calculator
    of NOAA, after Meeus, Astronomical Algorithms."""
    century = (seconds / 86400 + 2440587.5 - 2451545) / 36525
    mean = 280.46646 + century * (36000.76983 + century * 0.0003032)
    anomaly = np.radians(357.52911 + century * (
        35999.05029 - 0.0001537 * century))
    oval = 0.016708634 - century * (0.000042037 + 0.0000001267 * century)
    centre = (np.sin(anomaly) * (1.914602 - century * 0.004817)
              + np.sin(2 * anomaly) * (0.019993 - 0.000101 * century)
              + np.sin(3 * anomaly) * 0.000289)
    node = np.radians(125.04 - 1934.136 * century)
    seen = np.radians(mean + centre - 0.00569 - 0.00478 * np.sin(node))
    tilt = np.radians(23.439291 - 0.0130042 * century
                      + 0.00256 * np.cos(node))
    decline = np.arcsin(np.sin(tilt) * np.sin(seen))
    away = 1.000001018 * (1 - oval ** 2) / (
        1 + oval * np.cos(anomaly + np.radians(centre)))
    y, twice = np.tan(tilt / 2) ** 2, np.radians(2 * mean)
    late = np.degrees(                          # the equation of time
        y * np.sin(twice) - 2 * oval * np.sin(anomaly)
        + 4 * oval * y * np.sin(anomaly) * np.cos(twice)
        - y ** 2 / 2 * np.sin(2 * twice)
        - 1.25 * oval ** 2 * np.sin(2 * anomaly))

    def height(lat, lon):
        angle = np.radians(seconds / 240 % 360 - 180 + late + lon)
        return np.sin(np.radians(lat)) * np.sin(decline) \
            + np.cos(np.radians(lat)) * np.cos(decline) * np.cos(angle)
    return height, away ** -2


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def word(good):
    return GOOD if good else BAD


def listing(item):
    """How many errors and warnings a finding of the configuration has."""
    return item.get("errors", 0), item.get("warnings", 0)


def counted(errors, warnings):
    return " and ".join(f"{number} {what}{'' if number == 1 else 's'}"
                        for number, what in ((errors, "error"),
                                             (warnings, "warning"))
                        if number)


def written(time):
    return str(time.astype("datetime64[m]")).replace("T", " ")


def in_words(said):
    """The numbers of a line of DHSVM's input file; where they are the same,
    once."""
    values = [float(part) for part in said[0].split()]
    if len(values) > 1 and len(set(values)) == 1:
        return "{} in each", values[0]
    return " ".join(["{}"] * len(values)), *values


def unit_of(unit):
    return "" if unit == "1" else unit


def differing(old, new):
    """The keys of two configurations that differ, without `report`."""
    def leaves(data, before=""):
        found = {}
        for key, value in data.items():
            if before or key != "report":
                found |= leaves(value, f"{before}{key}.") \
                    if isinstance(value, dict) and value \
                    else {before + key: value}
        return found
    a, b = leaves(old), leaves(new)
    return sorted(key for key in {*a, *b}
                  if key not in a or key not in b or a[key] != b[key])


def files_in(data):
    """The files that a configuration names, by the lines of its text."""
    return re.findall(r"(?m)^[ -]*(?:path|polygon): (.+)$", yaml.safe_dump(
        data, default_flow_style=False, width=float("inf")))


def pieces(text):
    """The paragraphs of a text of the user, each as one line, and the lines
    that are to be copied, four spaces farther in, as they are."""
    made = [["p", ""]]
    for line in text.splitlines():
        kind = "pre" if line.startswith("    ") else "p"
        if not line.strip():
            made.append(["p", ""])
        elif made[-1] == ["p", ""]:
            made[-1] = [kind, line[4:] if kind == "pre" else line]
        else:
            made[-1][1] += f"\n{line[4:]}" if kind == "pre" else f" {line}"
    return [piece for piece in made if piece[1]]


def shared(times, new, others, old):
    """The times that both flows have, with a number in each. The flow with
    the shorter steps is added up to those of the other one."""
    step, theirs = np.diff(times).min(), np.diff(others).min()
    if step < theirs:
        times, new = others, added_up(times, new, others, theirs)
    elif theirs < step:
        others, old = times, added_up(others, old, times, step)
    _, i, j = np.intersect1d(times, others, return_indices=True)
    known = ~np.isnan(new[i]) & ~np.isnan(old[j])
    return times[i][known], new[i][known], old[j][known]


def added_up(times, flow, longer, step):
    """The water that a flow has in each of some longer steps, NaN where it
    does not have all of it."""
    where = np.searchsorted(longer, times, side="right") - 1
    inside = where >= 0
    inside[inside] = times[inside] < longer[where[inside]] + step
    inside &= ~np.isnan(flow)
    sums, count = (np.bincount(where[inside], weights, len(longer))
                   for weights in (flow[inside], None))
    return np.where(count == step / np.diff(times).min(), sums, np.nan)


def as_read(printed, own, where=""):
    """Where a configuration is printed otherwise than it was read. Of a
    path from the root of a disk the page has only the end."""
    if isinstance(own, dict) and isinstance(printed, dict):
        return [text for key in {**own, **printed} for text in (
            as_read(printed[key], own[key], f"{where}.{key}")
            if key in own and key in printed else [f"{where}.{key}"])]
    if isinstance(own, list) and isinstance(printed, list) \
            and len(own) == len(printed):
        return [text for i, both in enumerate(zip(printed, own))
                for text in as_read(*both, f"{where}.{i}")]
    if isinstance(own, str) and isinstance(printed, str) \
            and printed.startswith("\N{HORIZONTAL ELLIPSIS}/"):
        return [] if own.endswith(printed[1:]) else [where]
    return [] if printed == own else [where]


def of_the_runs_before(page):
    """What a reader has of each run that comes first: the configuration,
    which is the printed one with the changes that the page names; its
    folder, seen from that of the case, or None for one of its own; what has
    to be there too; and the folder of the state that it starts from, which
    the page does not tell how to make."""
    found = []
    for said in page.parts["again"].split("That run comes first.")[1:]:
        said = said.partition("The commands, in the folder of")[0]
        changes = re.search(
            r"is the one at the end of this part(?: with th(?:is change|ese "
            r"changes): (.*?))?\.(?= \S+(?: and \S+)* (?:is|are) one line "
            r"| Save before_)", said)[1]
        data = yaml.safe_load(page.files[-1])
        for change in changes.split("; ") if changes else ():
            gone, key, value = re.fullmatch(
                r"(no )?([^:]+)(?:: (.*))?", change).groups()
            *way, last = key.split(".")
            place = data
            for name in way:
                place = place.setdefault(name, {})
            if gone:
                del place[last]
            else:
                place[last] = yaml.safe_load(value)

        def part(pattern):
            """What stands there in the text, or None."""
            there = re.search(pattern, said)
            return there and there[1]
        found.append({
            "data": data, "place": "." if " beside " in said else part(
                r"Save before_.*? in (.+?), seen from the folder of"),
            "needs": part("It looks for its files from there, so (.+?) has "
                          "to be there too"),
            "lacks": part("That run starts from a state too, the one in "
                          r"(.+?), seen from the folder of .*?\. This page "
                          "does not tell how to make that one")})
    return found


# ------------------------------ the result -----------------------------
def compared(page, case):
    """For each table how many cells and numbers were compared, and what is
    not as it is here."""
    made, wanted = [], case.tables()
    for name in dict.fromkeys([*page.tables, *wanted]):
        rows, own = page.tables.get(name, [[]])[1:], wanted.get(name, [])
        wrong, cells, digits = [], 0, 0
        first = [row[0] for row in rows]
        if sorted(first) == sorted(map(str, (line[0] for line in own))) \
                and len(set(first)) == len(first):
            own = sorted(own, key=lambda line: first.index(str(line[0])))
        if name not in page.tables:
            wrong.append("is not in the page")
        elif name not in wanted:
            wrong.append("this program does not know it")
        elif len(rows) != len(own):
            wrong.append(f"has {len(rows)} rows, not {len(own)}")
        for row, line in zip(rows, own):
            if len(row) != len(line):
                wrong.append(f"{row}: not {len(line)} cells")
                continue
            for text, value in zip(row, line):
                if value is None:
                    if re.search(r"\d", text):
                        wrong.append(f"not looked at: {text}")
                    continue
                cells += 1
                digits += len(re.findall(NUMBER, text))
                if not agrees(text, value):
                    wrong.append(f"{row[0]}: {text!r} is {value}")
        made.append({"table": name, "rows": len(rows), "cells": cells,
                     "numbers": digits, "wrong": wrong})
    *typed, last = page.files
    typed = [[*map(shlex.split, text.splitlines())] for text in typed]
    own = case.commands()
    made.append({"table": "commands", "rows": len(typed), "cells": len(own),
                 "numbers": 0, "wrong": [] if typed == own else [
                     f"{typed} are {own}"]})

    def differs(printed, own):
        """But for the section `report`, which no build reads."""
        return [f"is printed otherwise: {where[1:]}" for where in as_read(
            *({key: value for key, value in data.items() if key != "report"}
              for data in (printed, own)))]
    printed = yaml.safe_load(last)
    made.append({"table": "configuration", "rows": 1, "cells": 0,
                 "numbers": 0, "wrong": differs(printed, case.read) + [
                     "has another section report"]
                 * bool(as_read(printed["report"], case.report))})
    own = pieces(case.report.get("preparation", ""))
    made.append({"table": "preparation", "rows": len(page.quoted),
                 "cells": len(own), "numbers": 0,
                 "wrong": [] if page.quoted == own else [
                     f"{page.quoted} are {own}"]})
    there, before = of_the_runs_before(page), case.before()
    made.append({"table": "the runs before", "rows": len(there),
                 "cells": 0, "numbers": 0, "wrong": [
                     f"are {len(before)}"] * (len(there) != len(before)) + [
                     text for run, folder in zip(there, before)
                     for text in differs(run["data"], yaml.safe_load(
                         (folder / "build.yaml").read_text()))]})
    wrong, digits, count, sentences = [], 0, 0, list(case.sentences())
    for part, words in ("flow", TOGETHER), ("runs", NO_ROUNDING):
        if page.parts[part].count(words) != sum(
                words in said for _, said, *_ in sentences):
            wrong.append(f"{part}: does not say as often {words!r}")
    for part, said, *values in sentences:
        found = re.findall(re.escape(said).replace(r"\{\}", NUMBER),
                           page.parts[part])
        count, digits = count + 1, digits + len(values)
        if len(found) != 1 or values and not all(map(
                is_same, found[0] if len(values) > 1 else found, values)):
            wrong.append(f"{part}: {found} is {values} in {said!r}")
    return [*made, {"table": "sentences", "rows": count, "cells": count,
                    "numbers": digits, "wrong": wrong}]


def main():
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("config", type=Path)
    parser.add_argument("example", type=Path, nargs="?")
    args = parser.parse_args()
    case = Case(args.config, args.example)
    page = Page((case.out / "report.html").read_text(encoding="utf-8"))
    rows = compared(page, case)
    for row in rows:
        print(f"{row['table']:20} {row['rows']:5} rows {row['cells']:5} "
              f"cells {row['numbers']:5} numbers"
              + "".join(f"\n    {text}" for text in row["wrong"]))
    return 1 if any(row["wrong"] for row in rows) else 0


if __name__ == "__main__":
    sys.exit(main())
