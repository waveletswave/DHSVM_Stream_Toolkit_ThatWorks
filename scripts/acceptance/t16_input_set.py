"""The whole input of DHSVM, on Camp Branch, Chiwawa and small cases (T16).

    export CB_MET=/path/to/met_file.txt       # as for t09_camp_branch_flows.py
    export CB_DHSVM=/path/to/DHSVM
    export CB_GDAL_PYTHON=/usr/bin/python3
    export CB_WORK=~/camp_branch
    export CHI_WORK=~/chiwawa_ef5             # as for t11_chiwawa_flows.py
    python scripts/acceptance/t16_input_set.py [--write FOLDER]

T12 to T15 gave DHSVM one part from this package at a time and kept the rest
of each case. Here every file comes from it: INPUT, the maps, the stream
files, the station files and the state at the start. DHSVM is started in the
folder that holds them, as a user does.

Part 1, the keys, on the small case of the tests (one day of made-up weather
on the terrain of Camp Branch).

- The list of keys that DHSVM looks for, made from its source, is the one
  against which the tests hold every key that is written
  (tests/fixtures/dhsvm/keys.csv). So is every key of the runs below.
- Each line of INPUT is left out once. DHSVM has to stop at it, but for the
  keys of GOES_ON, of which the source says why it does not. So no line is
  there for nothing.

Part 2, the present cases. The configuration gives the numbers that each case
has now, and names its soil depth, its forcing and its state files. On
Chiwawa the channel network is this package's, as in t11_chiwawa_flows.py.

- `present`: written by this package.
- `by_hand`: the case with its own files. Only the entries of HAND are set by
  hand to what the package writes for them, and the section [OUTPUT], which
  asks for a pixel, some maps and the state at the end. DHSVM writes the same
  output files for both, byte for byte.
- `reference`: the same without the entries of HAND. The flow of `present`
  against it, without a limit, says what they are worth. On Chiwawa one of
  them takes away the shadows of the terrain; the sun and the snow of both
  runs are reported for it.

Part 3, both basins from the start with `casewright build`, with each routing
engine: the package's own basin and network, the present numbers for soil,
vegetation and constants, a cold start.

- The build ends with status 0; wader finds no error and gives no warning in
  any of its rules.
- The first record, the last record and the spacing of every station file are
  Model Start, Model End and Time Step.
- DHSVM ends with status 0, has a record for every step from Model Start to
  Model End, and no number of its output is no number.
- A map for a time holds what the state for the same time holds.

Part 4, time.

- `andes` and `andes_20`: the other small case of the tests, in another UTM
  zone, year and clock, with steps of 30 and of 20 minutes. DHSVM has 48 and
  72 steps of the day. With `Time Step = 0.333333` by hand it has another
  number of seconds; what it does then is reported.
- The state that DHSVM writes in the middle of a run for a `State Date` is
  that of the end of a run that is one step longer. So the package writes the
  state at the end only. Reported for a wet and for a dry step of Camp
  Branch: the flow after it, from the one and from the other, against the run
  that goes on.

Part 5, how long a cold start is seen. Each run of part 3 is done again from
the state at its end, on Chiwawa twice. Reported for the outlet and, on
Chiwawa, for the three interior places of t11_chiwawa_flows.py: the flow of
each month from the cold start against that from the state at the end, and
the number of months after which it stays within 5% of it. No limit applies.

The time stamps are read as in t15_forcing.py, as DHSVM reads them now. Of
Camp Branch, whose station file is not in this repository, the tables have
differences in percent only.

16 runs of DHSVM of one to three years, four at a time, and about 150 short
ones: 14 minutes on four cores.

Exit status 1 if a criterion of parts 1 to 4 fails.
"""

import argparse
import json
import os
import re
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timedelta
from pathlib import Path

for needed in ("CB_MET", "CB_DHSVM", "CB_GDAL_PYTHON", "CB_WORK"):
    if needed not in os.environ:
        raise SystemExit(f"set {needed}; see the head of this file")

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import yaml  # noqa: E402

HERE = Path(__file__).resolve().parent
TESTS = HERE.parents[1] / "tests"
sys.path.insert(0, str(HERE.parent / "diagnostics" / "chiwawa_ef5"))
sys.path.insert(0, str(HERE))
sys.path.append(str(TESTS))

import t09_camp_branch_flows as cb  # noqa: E402
import t11_chiwawa_flows as chi  # noqa: E402
import t12_soil as t12  # noqa: E402
import t14_vegetation as t14  # noqa: E402
import t15_forcing as t15  # noqa: E402
import test_dhsvm_input as small  # noqa: E402
from common import CASE, CHI, DHSVM  # noqa: E402
from stranded_water import chiwawa_files  # noqa: E402

from casewright.channels import cut_depths  # noqa: E402
from casewright.config import load_config  # noqa: E402
from casewright.dhsvm.input_set import write_input_set  # noqa: E402
from casewright.dhsvm.settings import CONSTANTS  # noqa: E402
from casewright.dhsvm.streams import write_streams  # noqa: E402
from casewright.forcing import add_forcing  # noqa: E402
from casewright.routing import ENGINES  # noqa: E402
from casewright.soil import add_soil  # noqa: E402
from casewright.soil_depth import (add_cut_depths,  # noqa: E402
                                   add_soil_depth)
from casewright.standard_case import (Field, Source,  # noqa: E402
                                      StandardCase, read_case, write_case)
from casewright.terrain import terrain_case  # noqa: E402
from casewright.vegetation import add_vegetation  # noqa: E402

SOURCE = DHSVM.parents[1] / "src" / "DHSVM" / "sourcecode"
KEYS = TESTS / "fixtures" / "dhsvm" / "keys.csv"
# What DHSVM takes for two constants that are not there (InitConstants.c:127,
# 600 at e6f333d); the present cases do not have them.
OWN = {"Max Surface Snow Layer Depth": 0.125, "Fresh Snow Albedo": 0.85}
# The keys without which DHSVM goes on, and whether it then writes the same
# files. It has a value of its own for the first five, which is the one that
# is written (InitConstants.c:100-102, 127, 600). The next two belong to an
# option that is set otherwise (InitTables.c:151-155, 479-482). The numbers
# of [OUTPUT] are 0 then (InitDump.c:104-129).
GOES_ON = {
    "Routing Neighbors": True, "Precipitation Separation": True,
    "Snow Statistics": True, "Max Surface Snow Layer Depth": True,
    "Fresh Snow Albedo": True, "Capillary Drive 1": True,
    "Radiation Attenuation 1": True, "Number of Output Pixels": False,
    "Number of Model States": False, "Number of Map Variables": False,
    "Number of Image Variables": True, "Number of Graphics": True}
# What the package writes otherwise than the present cases have it: the
# coordinates with its own digits, and no shadows of the terrain.
HAND = (("AREA", "Extreme North"), ("AREA", "Extreme West"),
        ("AREA", "Center Latitude"), ("AREA", "Center Longitude"),
        ("AREA", "Grid Spacing"), ("OPTIONS", "Shading"))
ABSENT = {"OPTIONS": ("OVERLAND ROUTING",),
          "CONSTANTS": ("PRECIPITATION MULTIPLIER",),
          "SOILS": ("RESIDUAL WATER CONTENT", "MANNINGS N")}
STATES = ("Interception", "Snow", "Soil", "Channel")
CELL_WATER = 0.05           # m in the channels of the present cases
WITHIN = 5                  # percent
PARTED = {"wet": "the step with the most rain",
          "dry": "the end of the longest time without rain"}
AFTER = timedelta(days=14)
PASSES = {"cold": "a cold start", "second": "the state at the end of it",
          "third": "the state at the end of that"}


# ----------------------------- the two cases ---------------------------
class Basin:
    """What both cases have in common; mixed into the classes of T15."""

    task = "t16"

    def prepare(self):
        """The parts of a configuration that say what the case has now."""
        self.soil = t12.soils(self)[0]["present"]
        self.vegetation = t14.uniform(*t14.present(self.text))
        offset, start, last, step = t15.clock_and_period(self.text)
        self.clock, self.start, self.step = offset, start, step
        self.last = last - step         # where the last step begins now
        self.depth = np.fromfile(self.depth_file, "<f4").reshape(
            self.mask.shape)
        self.depth_map = {"map": "file", "path": t14.raster(
            self.folder / "soil_depth.tif", self.grid, self.depth, -9999.0)}
        tables = [(name, x, y, z, self.folder / "tables" / f"{i}.txt", path)
                  for i, (name, x, y, z, path) in enumerate(self.tables())]
        for *_, path, source in tables:
            t15.as_dhsvm_holds(source, path)
        self.stations = [row[:-1] for row in tables]
        return self

    def settings(self, **more):
        """The section `models.dhsvm` with what INPUT has now."""
        options, constants, area = (t12.entries(self.text, name) for name in (
            "OPTIONS", "CONSTANTS", "AREA"))
        return {
            "time_zone_meridian": float(area["Time Zone Meridian"]),
            "gradient": options["Gradient"].lower(),
            "variable_light_transmittance":
                options["Variable Light Transmittance"] == "TRUE",
            "constants": {name: float(constants.get(item.key)
                                      or OWN[item.key])
                          for name, item in CONSTANTS.items()},
            "start": "cold", **more}

    def configuration(self, folder, end, forcing, depth, settings):
        """A configuration with everything the case has now."""
        return {
            **self.terrain(folder), "schema_version": 1,
            "case": {"name": self.name, "output_dir": str(folder / "out")},
            "soil": {**self.soil, "depth": depth},
            "vegetation": self.vegetation,
            "forcing": {"utc_offset_hours": self.clock, "stamp": "start",
                        "on_clock_problem": "report", **forcing},
            "period": {**{key: self.moment(time) for key, time in (
                ("start", self.start), ("end", end))},
                "timestep_minutes": self.step // timedelta(minutes=1)},
            "models": {"dhsvm": settings}}

    def moment(self, time):
        return f"{time:%Y-%m-%dT%H:%M}{self.clock:+03.0f}:00"

    def tag(self, time):
        """The date in the names of the state files."""
        return f"{time:%m.%d.%Y.%H.%M.%S}"

    def folder_of(self, run):
        return self.runs / f"t16_{run}"


class CampBranch(Basin, t15.CampBranch):
    depth_file = cb.BINS / "soildepth.bin"
    states = cb.MAPS / "modelstate"
    runs = cb.WORK / "runs"
    points = {}
    # by hand in [OUTPUT]; asked() says the same to the package
    pixel = "slope", 267140.0, 3895380.0
    maps = (("Snow.Swq", 404, None, datetime(2016, 2, 1)),
            ("Soil.Moist", 501, 2, datetime(2017, 7, 1)))

    def __init__(self):
        super().__init__()
        self.prepare()

    def terrain(self, folder, engine="pyflwdir"):
        found = cb.configuration(folder, engine)
        return {key: found[key] for key in ("basin", "grid", "dem",
                                            "routing", "channels")}

    def network(self, config):
        """This package's network on the grid of the case, as new_network()
        of t09_camp_branch_flows.py has it."""
        network = terrain_case(config, crop=False)[0].network
        for table in (network.channel_cells, network.outlets):
            table["row"] -= cb.MARGIN
            table["col"] -= cb.MARGIN
        return network


class Chiwawa(Basin, t15.Chiwawa):
    depth_file = CHI / "input" / "soild.bin"
    states = CHI / "modelstate"
    runs = CASE / "run"         # two folders below the case: its INPUT file
    #                             names its files from there
    points = {name: name for name in ("p250", "p110", "p30")}
    pixel = "slope", 665000.0, 5318000.0
    maps = (("Snow.Swq", 404, None, datetime(1971, 4, 1)),
            ("Soil.Moist", 501, 2, datetime(1971, 7, 1)))

    def __init__(self):
        super().__init__()
        self.prepare()
        # the other order of the stations changes the last digits (T15)
        self.by_rows = sorted(self.stations, key=lambda row: (
            -t15.place(row[0])[0], t15.place(row[0])[1]))

    def terrain(self, folder, engine="pyflwdir"):
        found = chiwawa_files(CHI / "input", folder)
        # DHSVM has the DEM of PNNL as it is (issue #58). From 0.43% of the
        # basin its flow directions lead to no channel with the network of
        # pyflwdir, and from 1.81% with that of GRASS
        found["routing"] |= {"engine": engine, "max_stranded_share": 0.02}
        return found

    def network(self, config):
        return chi.package_network("pyflwdir", self.dem, self.grid,
                                   self.mask, 405000.0)[1]


def asked(basin):
    """The section `output` that asks for what [OUTPUT] asks by hand."""
    name, x, y = basin.pixel
    return {"streamflow": "all", "pixels": [{"name": name, "x": x, "y": y}],
            "maps": [{"variable": variable, "times": [basin.moment(time)],
                      **({"layer": layer} if layer else {})}
                     for variable, _, layer, time in basin.maps]}


def output_by_hand(basin):
    """The section [OUTPUT] as someone would write it for a run whose last
    step begins at ``basin.last``. DHSVM writes a map after the step that has
    its date, so the map of a time has the date of the step before it."""
    name, x, y = basin.pixel

    def date(time):
        return f"{time:%m/%d/%Y-%H}"
    lines = ["Output Directory = output/",
             "Initial State Directory = state/",
             "Number of Output Pixels = 1", f"Name 1 = {name}",
             f"North Coordinate 1 = {y}", f"East Coordinate 1 = {x}",
             "Number of Model States = 1",
             f"State Date 1 = {date(basin.last + basin.step)}",
             f"Number of Map Variables = {len(basin.maps)}"]
    for i, (_, number, layer, time) in enumerate(basin.maps, start=1):
        lines += [f"Map Variable {i} = {number}",
                  *([f"Map Layer {i} = {layer}"] if layer else []),
                  f"Number of Maps {i} = 1",
                  f"Map Date 1 {i} = {date(time - basin.step)}"]
    return "\n".join([*lines, "Number of Image Variables = 0",
                      "Number of Graphics = 0", ""])


# ----------------------------- the runs --------------------------------
def dhsvm(folder):
    """Run DHSVM in the folder that holds INPUT; return its exit status."""
    with open(folder / "log", "w") as log:
        return subprocess.run([os.environ["CB_DHSVM"], "INPUT"], cwd=folder,
                              stdout=log, stderr=subprocess.STDOUT
                              ).returncode


def finished(folder):
    """As dhsvm(); a run that does not end well ends the script."""
    if dhsvm(folder):
        raise SystemExit(f"DHSVM stopped, see {folder / 'log'}")
    return folder


def build(path):
    """Run `casewright build` as a command; return the folder of the input of
    DHSVM and what the command said."""
    done = subprocess.run([sys.executable, "-m", "casewright", "build", path],
                          capture_output=True, text=True)
    if done.returncode:
        raise SystemExit(f"{path}: casewright build failed\n{done.stderr}")
    out = yaml.safe_load(path.read_text())["case"]["output_dir"]
    return path.parent / out / "dhsvm", done.stdout


def empty(folder):
    shutil.rmtree(folder, ignore_errors=True)
    folder.mkdir(parents=True)
    return folder


# ----------------------------- the keys --------------------------------
def dhsvm_keys(source):
    """Every key that the C files in the folder ``source`` ask GetInitString
    for, as (section, key, file:line); %d stands for a number."""
    found = []
    for path in sorted(Path(source).glob("*.c")):
        text = path.read_text(encoding="latin-1")
        if "GetInitString(" not in text or path.name == "GetInit.c":
            continue
        section, listed, numbered = None, False, []
        for line, words in enumerate(text.splitlines(), start=1):
            where = f"{path.name}:{line}"
            here = re.search(r'\{\s*"([A-Z]+)",\s*"([^"]+)"', words)
            if here:                                # {"AREA", "GRID SPACING",
                found.append((here[1], here[2], where))
            if re.search(r"\*KeyStr\[\]\s*=", words):
                listed = True                       # KeyStr[] = {"HEIGHT",
            elif listed:
                numbered += [(key, where) for key in re.findall(
                    r'"([^"]+)"', words.partition("/*")[0])]
                listed = "}" not in words
            here = re.search(r'\*KeyStr\s*=\s*"([^"]+)"', words)
            if here:                                # KeyStr = "STATE DATE"
                numbered.append((here[1], where))
            here = re.search(r'SectionName(?:\[\])?\s*=\s*"([^"]+)"', words)
            if here:                    # it follows the keys, or comes before
                section = here[1]
            if section and numbered and not listed:
                found += [(section, key + (" %d %d" if key == "MAP DATE"
                                           else " %d"), place)
                          for key, place in numbered]
                numbered = []
            here = re.search(r'GetInitString\((\w+|"[^"]+"),\s*"([^"]+)"',
                             words)
            if here:
                found.append((section if here[1] == "SectionName"
                              else here[1].strip('"'), here[2], where))
            here = re.search(r'sprintf\(KeyName,\s*"([^"%]+%d)"', words)
            if here:                    # its section is in the next line
                found.append(("METEOROLOGY", here[1], where))
            if words.startswith("}"):
                section = None
    return found


def keys_of(source):
    """The list of the keys as the tests have it."""
    return "".join(",".join(row) + "\n" for row in (
        ("section", "key", "source"), *dhsvm_keys(source)))


def key_problems(path):
    """What is wrong with the keys of an INPUT file that this package wrote:
    a key that DHSVM does not look for, or one that has no use there."""
    known = {tuple(line.split(",")[:2])
             for line in KEYS.read_text().splitlines()[1:]}
    found = []
    for section, entries in small.read_input(path).items():
        for key in entries:
            forms = {re.sub(r" \d+$", " %d", key), re.sub(
                r" \d+ \d+$", " %d %d", key), key}
            if not any((section, form) in known for form in forms):
                found.append(f"{path}: DHSVM does not know {key}")
            if key.startswith(ABSENT.get(section, ("#",))):
                found.append(f"{path}: {key} is there")
    return found


def line_rows(folder):
    """One day of the small case without each line of INPUT in turn."""
    path = small.camp_branch(folder, {**small.DHSVM, "output": {
        "pixels": [{"name": "slope", "x": 267140, "y": 3895380}],
        "maps": [{"variable": "Soil.Moist", "layer": 1,
                  "times": ["2016-06-02"]}]}})
    whole = finished(build(path)[0])
    lines = (whole / "INPUT").read_text().splitlines()
    section, places = None, []
    for i, line in enumerate(lines):
        if line.startswith("["):
            section = line.strip("[]")
        elif "=" in line and not line.startswith("#"):
            places.append((i, section, line.partition("=")[0].strip()))

    def without(place):
        i, section, key = place
        short = empty(folder / "short" / str(i))
        for name in ("input", "forcing", "state"):
            (short / name).symlink_to(whole / name)
        (short / "output").mkdir()
        (short / "INPUT").write_text("\n".join(
            lines[:i] + lines[i + 1:]) + "\n")
        status = dhsvm(short)
        last = [line for line in (short / "log").read_text(
            errors="replace").splitlines() if line.strip()][-1:]
        return {"section": section, "key": key, "exit_status": status,
                "dhsvm_says": last[0].strip()[:90] if status and last else "",
                "output": "" if status else "the same"
                if same_files(whole, short)[1:] == (0, 0) else "other"}
    with ThreadPoolExecutor(os.cpu_count()) as pool:
        return list(pool.map(without, places)), whole


def same_files(old, new):
    """How many files the output of one run has, how many of them the other
    has with other bytes or not at all, and how many more it has."""
    files = {path.name: path.read_bytes()
             for path in (old / "output").iterdir()}
    others = {path.name: path.read_bytes()
              for path in (new / "output").iterdir()}
    return (len(files), sum(others.get(name) != content
                            for name, content in files.items()),
            len(set(others) - set(files)))


# ----------------------------- the present cases -----------------------
def present_case(basin):
    """The present case as this package has it: the grid, the DEM and the
    mask of the DHSVM input with this package's network, and all else from
    the configuration, in the order of `casewright build`."""
    folder = empty(basin.folder / "present")
    own = {"folder": str(own_states(basin)), "stamp": basin.tag(basin.start)}
    (folder / "case.yaml").write_text(yaml.safe_dump(basin.configuration(
        folder, basin.last + basin.step,
        t15.station_section(basin.stations), basin.depth_map,
        basin.settings(start=own, output=asked(basin)))))
    config = load_config(folder / "case.yaml", check_files=False)
    network = basin.network(config)
    # with 5 cm of water in each channel, as both cases had it before
    (Path(own["folder"]) / f"Channel.State.{own['stamp']}").write_text(
        "".join(f"{r.reach_id} {r.width * r.length * CELL_WATER:.6f}\n"
                for r in network.reaches.itertuples()))
    known = Source("the DHSVM input of the case", "", "")
    dem = np.where(basin.dem == -9999, np.nan, basin.dem)
    case = StandardCase(basin.name, basin.grid, {
        "basin_mask": Field(basin.mask.astype("uint8"), ("input",)),
        "elevation": Field(dem.astype("float32"), ("input",))},
        dict.fromkeys(("input", *network.sources), known), network)
    add_soil(case, config.soil)
    add_soil_depth(case, config.soil.depth)
    add_cut_depths(case, config.channels)
    add_vegetation(case, config.vegetation, config.period)
    add_forcing(case, config.forcing, config.period, t15.MAX_STATIONS)
    write_case(case, folder / "standard_case")
    case = read_case(folder / "standard_case")
    made = empty(folder / "dhsvm")
    notes = write_input_set(case, config.dhsvm, config.period, made)
    return case, made, notes


def own_states(basin):
    """A copy of the state files of the case, but for its channels."""
    folder = empty(basin.folder / "own_state")
    for path in basin.states.glob(f"*.State.{basin.tag(basin.start)}.bin"):
        shutil.copy(path, folder)
    return folder


def by_hand(basin, case, made):
    """The run folders `reference` and `by_hand`: the INPUT file of the case
    with its own files, and the network of this package written for it."""
    network = basin.network(load_config(
        basin.folder / "present" / "case.yaml", check_files=False))
    network.channel_cells["cut_depth"] = cut_depths(network, basin.depth)
    text = basin.text
    start, end = t12.section(text, "OUTPUT")
    text = text[:start] + output_by_hand(basin) + text[end:]
    written = (made / "INPUT").read_text()
    folders = []
    for run in ("reference", "by_hand"):
        folder = empty(basin.folder_of(run))
        (folder / "output").mkdir()
        shutil.copytree(basin.folder / "own_state", folder / "state")
        reaches = network.reaches
        write_streams(network, basin.depth, basin.grid.dx * basin.grid.dy,
                      folder, {reach: f"reach_{reach}" for reach, down in zip(
                          reaches.reach_id, reaches.downstream_id) if down})
        for key, name in (("Class", "class"), ("Network", "network"),
                          ("Map", "map")):
            text = t12.set_entry(text, "ROUTING", f"Stream {key} File",
                                 folder / f"stream.{name}.dat")
        if run == "by_hand":
            for section, key in HAND:
                text = t12.set_entry(text, section, key, t12.entries(
                    written, section)[key])
        (folder / "INPUT").write_text(text)
        folders.append(folder)
    return folders


def entry_rows(basin, made):
    """The options, the area, the time and the constants before and after."""
    rows = []
    written = small.read_input(made / "INPUT")
    for section in ("OPTIONS", "AREA", "TIME", "CONSTANTS"):
        old = {key.upper(): value for key, value in t12.entries(
            basin.text, section).items()}
        new = written[section]
        for key in dict.fromkeys([*old, *new]):
            a, b = old.get(key, ""), new.get(key, "")
            rows.append({
                "basin": basin.name, "section": section, "key": key,
                "present": "" if "/" in a and section == "OPTIONS" else a,
                "written": b, "same": "not written" if key not in new
                else "new" if key not in old
                else "yes" if held(a) == held(b) else "no"})
    return rows


def held(value):
    """A value as DHSVM holds it: a date, a 4-byte float, or a word."""
    try:
        return np.float32(float(value))
    except ValueError:
        return re.sub(r"(-\d\d):00$", r"\1", value).upper()


# ----------------------------- the cases from the start ----------------
def from_the_start(basin, engine):
    """The configuration of a whole case, and its last day. The run ends
    where the last step of the present case begins, after whole days."""
    folder = empty(basin.folder / f"{engine}_cold")
    if basin.name == "camp_branch":
        stations, depth = basin.stations, {"map": "formula", "least_m": 2.0,
                                           "greatest_m": 6.0}
    else:
        # PNNL's own map is not the formula's (T13). It ends at the mask,
        # and the basin of the build has a few cells beyond it
        stations = basin.by_rows
        depth = {**basin.depth_map, "missing_in_basin": "nearest"}
    ends = {"times": [basin.moment(basin.maps[0][3]),
                      basin.moment(basin.last)]}
    data = basin.configuration(folder, basin.last, t15.station_section(
        stations), depth, basin.settings(output={
            "streamflow": "all", "maps": [
                {"variable": "Snow.Swq", **ends},
                {"variable": "Snow.TPack", **ends},
                {"variable": "Precip.IntRain", "layer": 1, **ends},
                {"variable": "Soil.Moist", "layer": 1, **ends},
                {"variable": "Soil.Moist", "layer": 3, **ends}]}))
    data |= basin.terrain(folder, engine)
    return folder, data


def built(basin, engine):
    """Build a case from the start and run it: from a cold start, and then
    from the state at the end of the run before it."""
    folder, data = from_the_start(basin, engine)
    found = {}
    for run in PASSES if basin.name == "chiwawa" else ("cold", "second"):
        if found:
            folder = empty(basin.folder / f"{engine}_{run}")
            data["case"]["output_dir"] = str(folder / "out")
            data["models"]["dhsvm"]["start"] = {
                "folder": str(found[before] / "output"),
                "stamp": basin.tag(basin.last)}
        path = folder / "case.yaml"
        path.write_text(yaml.safe_dump(data))
        made, said = build(path)
        if not found:
            checked = wader(basin.name, engine, made)
            first = said
        elif "was made with" in said:
            raise SystemExit(f"{path}: a state of the same case is told to "
                             "have been made with other soil or vegetation")
        found[run], before = finished(made), run
    return found, checked, first


def wader(name, engine, folder):
    """What wader says of an input set, rule by rule."""
    done = subprocess.run([sys.executable, "-m", "wader", "check", "dhsvm",
                           "INPUT", "--workdir", ".", "--json"], cwd=folder,
                          capture_output=True, text=True)
    if not done.stdout:
        raise SystemExit(f"wader, {folder}: {done.stderr.strip()}")
    rows = []
    for result in json.loads(done.stdout)["results"]:
        kinds = [item["severity"] for item in result["findings"]]
        rows.append({"basin": name, "engine": engine,
                     "rule": result["rule"]["id"],
                     "outcome": result["outcome"],
                     "errors": kinds.count("error"),
                     "warnings": kinds.count("warning"),
                     "summary": result["summary"]})
    return rows


def step_row(name, run, folder):
    """Whether the forcing and the output of a run hold every step."""
    time = small.read_input(folder / "INPUT")["TIME"]
    start, end = (small.moment(time[key]) for key in ("MODEL START",
                                                      "MODEL END"))
    step = timedelta(seconds=round(float(time["TIME STEP"]) * 3600))
    steps = (end - start) // step + 1
    wanted = pd.date_range(start, end, freq=step)
    station_files = sorted((folder / "forcing").iterdir())
    good = sum(records_of(path, "%m/%d/%Y-%H:%M").equals(wanted)
               for path in station_files)
    balance = records_of(folder / "output" / "Mass.Balance",
                         "%m/%d/%Y-%H:%M:%S", 1)
    texts = [path for path in (folder / "output").iterdir()
             if path.suffix != ".bin"]
    return {
        "basin": name, "run": run, "model_start": time["MODEL START"],
        "model_end": time["MODEL END"], "time_step_h": time["TIME STEP"],
        "steps": steps, "station_files": len(station_files),
        "files_with_these_steps": good,
        "steps_of_dhsvm": len(balance),
        "from_the_first_to_the_last":
            "yes" if balance.equals(wanted) else "no",
        "files_with_nan": sum(bool(re.search(
            r"(?i)\b-?(nan|inf)\b", path.read_text())) for path in texts),
        "mass_error_mm": float(re.search(
            r"Mass Error \(mm\)\.*\s+(\S+)", (
                folder / "output" / "Mass.Final.Balance").read_text())[1])}


def records_of(path, form, head=0):
    """The time stamps of a table."""
    stamps = [line.split(maxsplit=1)[0]
              for line in path.read_text().splitlines()[head:]]
    return pd.DatetimeIndex(pd.to_datetime(stamps, format=form))


def map_rows(name, run, folder):
    """The last map of each variable against the state at the end, in the
    basin; DHSVM writes both."""
    text = (folder / "INPUT").read_text()
    area = t12.entries(text, "AREA")
    shape = -1, int(area["Number of Rows"]), int(area["Number of Columns"])
    inside = np.fromfile(folder / "input" / "mask.bin", "u1").reshape(
        shape)[0] == 1

    def maps(pattern):
        path, = (folder / "output").glob(pattern)
        return np.fromfile(path, "<f4").reshape(shape)[:, inside]
    rows = []
    # the place of each in its state file: states.py
    for variable, state, place in (
            ("Snow.Swq", "Snow", 2), ("Snow.TPack", "Snow", 4),
            ("1.Precip.IntRain", "Interception", 0),
            ("1.Soil.Moist", "Soil", 0), ("3.Soil.Moist", "Soil", 2)):
        made = maps(f"Map.{variable}.bin")
        own = maps(f"{state}.State.*.bin")[place]
        rows.append({"basin": name, "run": run, "map": variable,
                     "maps": len(made), "cells": own.size,
                     "cells_as_in_the_state": int((made[-1] == own).sum()),
                     "cells_that_changed_since_the_map_before": int(
                         (made[-1] != made[-2]).sum())})
    return rows


# ----------------------------- the flows -------------------------------
def flow(folder):
    """The flow of each reach in each time step, m3."""
    lines = (folder / "output" / "Streamflow.Only").read_text().splitlines()
    names = [name.strip('"') for name in lines[0].split()[1:]]
    rows = [line.split() for line in lines[1:]]
    return pd.DataFrame(
        [[float(value) for value in row[1:]] for row in rows],
        pd.to_datetime([row[0] for row in rows], format="%m.%d.%Y-%H:%M:%S"),
        names)


def places(basin, case):
    """The reaches that are compared, {place: name of the reach}: the outlet
    and, on Chiwawa, the interior places of t11_chiwawa_flows.py."""
    found = {"outlet": "outlet_1"}
    if basin.points:
        network, grid = case.network, case.grid
        # chi.match() counts rows and columns on the grid of PNNL's case
        network.channel_cells["row"] += round(
            (basin.grid.north - grid.north) / grid.dy)
        network.channel_cells["col"] += round(
            (grid.west - basin.grid.west) / grid.dx)
        found |= {name: f"reach_{reach}"
                  for reach, name in chi.match(network).items()}
    return found


def change_rows(basin, case, reference, present):
    """What the entries of HAND are worth in flow."""
    old, new = (flow(folder).iloc[5 * timedelta(days=1) // basin.step:]
                for folder in (reference, present))
    return [{"basin": basin.name, "run": "present", "against": "reference",
             "point": place, **t12.change(new[reach], old[reach])}
            for place, reach in places(basin, case).items()]


def shadow_rows(folders):
    """What the shadows of the terrain do on Chiwawa: means over the basin,
    from the balance of the runs with and without them. The columns of it are
    named in MassBalance.c:90-106."""
    rows = []
    for name, folder in folders.items():
        path = folder / "output" / "Mass.Balance"
        head, *lines = path.read_text().splitlines()
        table = pd.DataFrame(
            [[float(value) for value in line.split()[1:]] for line in lines],
            records_of(path, "%m/%d/%Y-%H:%M:%S", 1), head.split()[1:])
        rows.append({
            "basin": "chiwawa", "run": name,
            "shortwave_w_m2": rounded(table["PixelShortIn"].mean()),
            "evapotranspiration_mm": rounded(1000 * table["TotalET"].sum()),
            "water_from_the_snow_mm": rounded(1000 * table["Melt"].sum()),
            **{f"snow_{day}_mm": rounded(1000 * table["Swq"][day].iloc[0])
               for day in ("1971-04-01", "1971-06-01", "1971-07-01",
                           "1971-10-01")}})
    return rows


def monthly(series, step):
    """The mean flow of each month, m3/s."""
    return series.groupby(series.index.strftime("%Y-%m")).mean() \
        / step.total_seconds()


def rounded(value, digits=1):
    """A number for a table; 0 without a sign."""
    return round(float(value), digits) + 0.0


def settled(differences):
    """After how many months all that follow stay within the limit."""
    outside = np.flatnonzero(np.abs(differences) > WITHIN)
    return int(outside[-1]) + 1 if len(outside) else 0


def warm_up_rows(basin, engine, found):
    """The flow of each month of a pass against the next one."""
    case = read_case(found["cold"].parent / "standard_case")
    runs = {name: flow(folder) for name, folder in found.items()}
    months, rows = [], []
    names = list(runs)
    for place, reach in places(basin, case).items():
        mean = {name: monthly(table[reach], basin.step)
                for name, table in runs.items()}
        for name, following in zip(names, names[1:]):
            change = 100 * (mean[name] / mean[following] - 1)
            row = {"basin": basin.name, "engine": engine, "point": place,
                   "from": PASSES[name], "against": PASSES[following],
                   "months": len(change),
                   "months_until_within_5_pct": settled(change),
                   "first_month_pct": rounded(change.iloc[0]),
                   "last_month_pct": rounded(change.iloc[-1]),
                   "all_pct": t12.percent(runs[name][reach].sum(),
                                          runs[following][reach].sum()) + 0.0}
            if basin.name == "chiwawa":
                row |= {"first_month_m3_s": rounded(mean[name].iloc[0], 2),
                        "first_month_of_the_other_m3_s": rounded(
                            mean[following].iloc[0], 2)}
            rows.append(row)
            months += [{"basin": basin.name, "engine": engine,
                        "point": place, "from": PASSES[name],
                        "against": PASSES[following], "month": month,
                        "difference_pct": rounded(value)}
                       for month, value in change.items()]
    return rows, months


# ----------------------------- time ------------------------------------
def time_rows(folder):
    """The small case of another place with two time steps, and by hand with
    a step that is not one."""
    rows, folders = [], []
    for name, minutes in (("andes", 30), ("andes_20", 20)):
        path = small.andes_case(empty(folder / name),
                                timedelta(minutes=minutes))
        folders.append(finished(build(path)[0]))
        rows.append(step_row("andes", name, folders[-1]))
    other = empty(folder / "andes_by_hand") / "dhsvm"
    shutil.copytree(folders[-1], other, ignore=lambda path, names: [
        name for name in names if Path(path).name == "output"])
    (other / "INPUT").write_text(t12.set_entry(
        (other / "INPUT").read_text(), "TIME", "Time Step", "0.333333"))
    status = dhsvm(other)
    said = [line for line in (other / "log").read_text().splitlines()
            if line.strip()]
    rows.append({"basin": "andes", "run": "andes_20, step by hand",
                 "time_step_h": "0.333333", "dhsvm_exit_status": status,
                 "dhsvm_says": said[-1].strip() if status else ""})
    return rows, folders


def state_rows(basin, wet):
    """The first two months of Camp Branch in one run, and in two that part
    at a wet and at a dry time: from the state there at the end of a run, and
    from the one that a run writes there in its middle. All start from the
    state at the end of the run ``wet``, when the soil is no longer that of a
    cold start."""
    end = datetime(2016, 3, 1)
    settings = basin.settings()

    def part(name, first, last, state):
        folder = empty(basin.folder / "states" / name)
        data = basin.configuration(
            folder, last, t15.station_section(basin.stations),
            {"map": "formula", "least_m": 2.0, "greatest_m": 6.0},
            {**settings, "start": {"folder": str(state[0] / "output"),
                                   "stamp": basin.tag(state[1])}})
        data["period"]["start"] = basin.moment(first)
        (folder / "case.yaml").write_text(yaml.safe_dump(data))
        return build(folder / "case.yaml")[0]

    def files(folder, time):
        return [(folder / "output").joinpath(
            f"{kind}.State.{basin.tag(time)}" + ".bin" * (kind != "Channel")
            ).read_bytes() for kind in STATES]
    before = wet, basin.last
    whole = part("whole", basin.start, end, before)
    times = parting_times(whole)
    text = t12.set_entry((whole / "INPUT").read_text(), "OUTPUT",
                         "Number of Model States", 1 + len(times))
    for i, time in enumerate(times.values(), start=2):
        text = t12.set_entry(text, "OUTPUT", f"State Date {i}",
                             f"{time:%m/%d/%Y-%H:%M}")
    (whole / "INPUT").write_text(text)
    finished(whole)
    rows = []
    for name, time in times.items():
        short = finished(part(f"{name}_short", basin.start, time, before))
        longer = finished(part(f"{name}_longer", basin.start,
                               time + basin.step, before))
        for run, last, said in (
                (short, time, "at the end of a run, same date"),
                (longer, time + basin.step,
                 "at the end of a run, one step later")):
            rows.append({
                "parted_at": PARTED[name], "state": "in the middle of a run",
                "compared_with": said, "files": len(STATES),
                "files_the_same": sum(a == b for a, b in zip(
                    files(whole, time), files(run, last)))})
        reference = flow(whole)["outlet_1"][time:time + AFTER - basin.step]
        for source, said in ((short, "at the end of a run"),
                             (whole, "in the middle of a run")):
            after = flow(finished(part(
                f"{name}_after_{source.parents[1].name}", time, time + AFTER,
                (source, time))))["outlet_1"]
            difference = 100 * (after - reference) / reference.mean()
            rows.append({
                "parted_at": PARTED[name], "state": said,
                "compared_with": "the run that goes on",
                f"flow_of_{AFTER.days}_days_pct": rounded(
                    100 * (after.sum() / reference.sum() - 1), 2),
                "largest_difference_of_a_step_pct_of_the_mean": rounded(
                    difference.abs().max(), 1)})
    return rows


def parting_times(folder):
    """The step with the most rain, and the last one of the longest time
    without any, of a month in the station file of a run."""
    station, = (folder / "forcing").iterdir()
    rain = pd.read_csv(station, sep=r"\s+", header=None, index_col=0).iloc[
        :, -1]
    rain.index = pd.to_datetime(rain.index, format="%m/%d/%Y-%H:%M")
    rain = rain["2016-01-10":"2016-02-10"]
    spells = rain.gt(0).cumsum()
    longest = spells[spells == spells.value_counts().idxmax()]
    return {"wet": rain.idxmax().to_pydatetime(),
            "dry": longest.index[-1].to_pydatetime()}


# ----------------------------- the script ------------------------------
def tables_of(basins, cases, found, lines):
    """The tables of the record, from the output of the runs."""
    tables = {name: [] for name in (
        "entries", "compared", "flow_change", "wader", "steps", "maps",
        "warm_up", "warm_up_months")}
    tables["lines"] = lines
    for basin in basins:
        case, present, reference, by_hand = cases[basin.name]
        tables["entries"] += entry_rows(basin, present)
        files, other, more = same_files(by_hand, present)
        tables["compared"].append({
            "basin": basin.name, "run": "present", "compared_with": "by_hand",
            "files": files, "not_the_same": other, "more_files": more})
        tables["flow_change"] += change_rows(basin, case, reference, present)
        if basin.name == "chiwawa":
            tables["shadows"] = shadow_rows({"reference": reference,
                                             "present": present})
        tables["steps"].append(step_row(basin.name, "present", present))
        for engine in ENGINES:
            runs, checked, _ = found[basin.name, engine]
            tables["wader"] += checked
            tables["steps"] += [step_row(basin.name, f"{engine}_{run}",
                                         folder)
                                for run, folder in runs.items()]
            tables["maps"] += map_rows(basin.name, f"{engine}_cold",
                                       runs["cold"])
            rows, months = warm_up_rows(basin, engine, runs)
            tables["warm_up"] += rows
            tables["warm_up_months"] += months
    return tables


def failures(tables, inputs):
    """The criteria of parts 1 to 4 that are not met."""
    failed = [problem for path in inputs for problem in key_problems(path)]
    failed += [f"without {row['key']} DHSVM ends with status "
               f"{row['exit_status']}, output {row['output']}"
               for row in tables["lines"]
               if row["output"] != {None: "", True: "the same",
                                    False: "other"}[GOES_ON.get(row["key"])]]
    failed += [f"{row['basin']}: {row['not_the_same']} of {row['files']} "
               f"files are not those of {row['compared_with']}, "
               f"{row['more_files']} more" for row in tables["compared"]
               if not row["files"] or row["not_the_same"]
               or row["more_files"]]
    failed += [f"{row['basin']}, {row['engine']}: {row['rule']} "
               f"{row['outcome']}, {row['errors']} errors, {row['warnings']} "
               "warnings" for row in tables["wader"]
               if row["outcome"] != "pass" or row["errors"]
               or row["warnings"]]
    rules = {(row["basin"], row["engine"]): 0 for row in tables["wader"]}
    for row in tables["wader"]:
        rules[row["basin"], row["engine"]] += 1
    failed += [f"{key}: {count} rules, not 14"
               for key, count in rules.items() if count != 14]
    failed += [f"{row['basin']}, {row['run']}: {row['station_files']} "
               f"station files, {row['files_with_these_steps']} with the "
               f"{row['steps']} steps; DHSVM has {row['steps_of_dhsvm']}; "
               f"{row['files_with_nan']} files with nan"
               for row in tables["steps"] if "steps" in row and (
                   not row["station_files"]
                   or row["files_with_these_steps"] != row["station_files"]
                   or row["from_the_first_to_the_last"] != "yes"
                   or row["files_with_nan"])]
    failed += [f"{row['basin']}, {row['run']}, {row['map']}: "
               f"{row['cells_as_in_the_state']} of {row['cells']} cells are "
               "those of the state" for row in tables["maps"]
               if row["cells_as_in_the_state"] != row["cells"]]
    failed += [f"parted at {row['parted_at']}: the state in the middle of a "
               f"run has {row['files_the_same']} of {row['files']} files of "
               f"that {row['compared_with']}" for row in tables["states"]
               if "files" in row and (row["files_the_same"] == row["files"])
               != row["compared_with"].endswith("one step later")]
    return failed


def main():
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--write", type=Path, metavar="FOLDER")
    args = parser.parse_args()

    failed = [] if keys_of(SOURCE) == KEYS.read_text() else [
        f"{KEYS} is not the list that the source gives"]
    basins = Chiwawa(), CampBranch()        # the long runs first
    work = basins[1].folder / "small"
    lines, small_case = line_rows(empty(work / "lines"))
    times, small_cases = time_rows(work)

    cases = {}
    for basin in basins:
        case, present, notes = present_case(basin)
        cases[basin.name] = case, present, *by_hand(basin, case, present)
        if basin.name == "chiwawa":         # its forcing is public
            print("[chiwawa, present] " + "\n    ".join(notes))
    with ThreadPoolExecutor(4) as pool:
        chains = {(basin.name, engine): pool.submit(built, basin, engine)
                  for basin in basins for engine in ENGINES}
        list(pool.map(finished, [folder for found in cases.values()
                                 for folder in found[1:]]))
        found = {key: chain.result() for key, chain in chains.items()}
    for engine in ENGINES:
        print(f"[chiwawa, {engine}] " + found["chiwawa", engine][2])

    tables = tables_of(basins, cases, found, lines)
    tables["steps"] += times
    tables["states"] = state_rows(
        basins[1], found["camp_branch", "pyflwdir"][0]["cold"])
    for name, rows in tables.items():
        print(f"\n{name}\n" + pd.DataFrame(rows).to_string(index=False))
        if args.write:
            args.write.mkdir(parents=True, exist_ok=True)
            pd.DataFrame(rows).to_csv(args.write / f"{name}.csv",
                                      index=False, lineterminator="\n")
    failed += failures(tables, [
        folder / "INPUT" for folder in (
            small_case, *small_cases, *(c[1] for c in cases.values()),
            *(run for runs, *_ in found.values() for run in runs.values()))])
    print("\n" + ("\n".join(failed) or "all criteria are met"))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
