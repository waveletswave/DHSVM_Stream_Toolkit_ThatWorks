"""What it changes on Chiwawa to run DHSVM without terrain shading.

    export CHI_WORK=~/chiwawa_ef5             # as for t11_chiwawa_flows.py
    bash scripts/diagnostics/chiwawa_ef5/setup.sh       # once
    python scripts/acceptance/terrain_shading.py [--write FOLDER]

This package writes `Shading = FALSE`, and DHSVM gives every cell the sunlight
of flat, open ground. With TRUE it multiplies the direct light by a map for
the month and the step of the day, in which the slope, the aspect and the
shadows of the ridges are one number (MakeLocalMetData.c:174-208). What that
is worth was measured with PNNL's example as it is, and two things in the
example have a part in the answer that is not the shading. It reads its
weather three hours late (docs/audit/forcing_2026_12_27.md), and its first
state holds snow that is left over from earlier years
(docs/audit/end_to_end_2026_12_28.md). Here the year runs with and without the
maps, with either as it is and put right.

Three things of the example change and no other:

- the clock: `late` with its tables of the weather as they are, `right` with
  every stamp in them three hours earlier;
- the old snow: `yes` with its first state as it is, `no` with 0 for every
  number of the snow in it, inside the basin;
- the maps: `pnnl` as the example has them, `none` with `Shading = FALSE`.

Each of these eight ways runs the water year 1971 three times in a row, the
second and third time from the state at the end of the time before.

What in the maps does it is seen with other sets of them. PNNL's own programs
make eight from the DEM of the example, with some of their words changed
(CHANGES below). With the right clock and no old snow the year runs twice in a
row with each:

- `slope`: the slope and the aspect of each cell, and no ridge is in the way
  of the sun;
- `ridges`: the shadows of the ridges, and the light falls on flat ground;
- `flat`: neither. What is left is what the maps take away by themselves: they
  hold whole numbers, and the mean of three hours, some of them dark;
- `sky`, one year: as `flat`, but with the example's map of the part of the
  sky that a cell sees. DHSVM has a line that multiplies the diffuse light by
  it (MakeLocalMetData.c:215), but unless the weather comes from MM5 it puts 1
  in every cell as soon as it has read the map (InitMetMaps.c:73-86);
- `mended`: the maps of the example with two faults of the program put right.
  It turns the aspect of every slope that faces west by 43 degrees, for it
  adds the degrees of a radian, 57.3, where a circle has 2 pi (line 588 of
  make_shade_maps_bin.c). And it looks for a ridge only as far as the height
  times the tangent of the sun's altitude, where the shadow is as long as the
  height divided by it (line 641);
- `mended_area`: `mended`, and the light is that on a square metre of the map.
  The program gives the light on a square metre of the slope. A slope has more
  of them than the map, and DHSVM counts light, snow and water by the map. So
  with the program's numbers the basin as a whole loses light;
- `mended_all`: `mended_area`, and the maps hold the nearest whole number. Both
  programs cut off the decimals, the first for every hour, the second for the
  mean of three hours;
- `dim`: as `flat`, with 9% less direct light everywhere. That is what the
  slopes lose in `mended`: their mean cosine is 0.91.

One set more owes nothing to PNNL's programs, to see whether `mended_all` is
right:

- `own`: the direct light on a square metre of the map over that on flat
  ground, both summed over the three hours of a step (own_maps below).

What the map of the sky would do is seen with a build of DHSVM in which one
thing is changed (KEPT below): with maps of the shading it keeps that map as
it has read it. It runs with three of the sets:

- `flat_sky`, one year: with `flat`, whose map of the sky is 1 everywhere;
- `mended_all_sky`: with `mended_all` and the example's map of the sky, which
  is for a square metre of the slope, as its other maps are;
- `own_sky`: with `own` and a map made in the same way: the light of a sky
  that is equally bright everywhere on a square metre of the map, over that on
  flat, open ground.

The run without the maps is compared with each run that has some and is like
it in all else: without the first five days, for the year, November to March
and each month, the day of low flow, the highest 1% of the steps and the
efficiency of the daily flow, at the outlet and at three reaches inside, as in
t12_soil.py. The second year without maps, with `mended_all` and with `own`,
all with the right clock and no old snow, is compared at each of the 494
reaches, too, beside the land above its lower end and the light on it. There
is no limit for any of that.

Criteria:

- DHSVM ends with status 0 and has a record for every step and no number that
  is none. The mass error is at most 1 mm, as for every present case in
  t18_end_to_end.py.
- Nine of the runs were made for T18, too. They have the water balance that
  its record has, within 1 mm in every number. DHSVM takes the tables of the
  weather in the order in which the folder lists them, so on another computer
  the last digits can be others.
- PNNL's programs, with nothing changed, make the maps of the example. On
  another computer a last digit can be another: up to 0.1% of the cells.
- With `sky` DHSVM writes the same files as with `flat`, byte for byte, and
  with `flat_sky` as well: where the map of the sky is 1, the changed DHSVM is
  the one that it was built from.
- The land of every reach is that in the record of T18.

Tables, with --write:

runs.csv                 the water balance of each run, mm over the basin, the
                         snow at the end of May and of the year, and the
                         sunlight that the basin gets
flow_change.csv          the runs without the maps against those with them
flow_change_monthly.csv  the same for each month, %
against_mended_all.csv   the runs with each other set of maps and without any
                         against `mended_all`: right clock, no old snow,
                         second year
months.csv               the flow, the snow at the end and the evapotrans-
                         piration of each month of each run
flow_by_day.csv          the flow of each day at the outlet in the second year
                         of each way, m3/s
light.csv                what each set of maps multiplies the direct light by,
                         for each month and step of the day, and the map of
                         the sky: the mean of the basin, 1 for flat, open
                         ground
reaches.csv              every reach: its land, the direct light on it on a
                         day in May, 1 for flat ground, and the run without
                         the maps against that with `mended_all` and `own`
reaches_in_short.csv     the reaches of like size: how many have over 20% more
                         or less flow in May without the maps and how many an
                         efficiency below 0.9, what the lowest and the highest
                         tenth of them have, and the median in May for the
                         quarter with the least and with the most light

46 runs of DHSVM, four at a time, in about 45 minutes. No other script may use
CHI_WORK meanwhile. Exit status 1 if a criterion fails.
"""

import argparse
import re
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timedelta
from itertools import product
from pathlib import Path
from typing import NamedTuple

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "diagnostics" / "chiwawa_ef5"))

from common import (BASELINE, CASE, CELL, CHI, DHSVM,  # noqa: E402
                    INTERIOR, KM2, START_TAG, TOOLKIT, add_save, grid,
                    records, set_entries, streamflow)

from casewright.dhsvm.directions import dhsvm_targets  # noqa: E402
from casewright.sun import _course  # noqa: E402

RUNS = CASE / "run"         # as deep below the case as PNNL's paths need it
START, END = datetime(1970, 10, 1), datetime(1971, 10, 1)
STEP = timedelta(hours=3)
END_TAG = f"{END:%m.%d.%Y.%H.%M.%S}"
LEFT_OUT = timedelta(days=5)
WINTER = (11, 12, 1, 2, 3)
POINTS = {"outlet": "Chiwawa", **{name: name for name in INTERIOR.values()}}
BROKEN = 1                  # mm, the mass error of a run
SAME = 1                    # mm, from the record of T18
SAME_LAND = 0.0015          # km2, the same; both are rounded to 0.001
T18 = TOOLKIT / "docs/audit/end_to_end_2026_12_28"


# PNNL's programs for the maps, and what is changed in them
PROGRAMS = DHSVM.parents[1] / "src" / "DHSVM" / "program"
LEVEL = ("(*slope)[ny][nx] = atan(rr);", "(*slope)[ny][nx] = 0;")
OPEN = ("if (start_elev > 0) {", "if (0) {")            # no look for a ridge
TURN = ("57.29578 + (*aspect)", "2 * PI + (*aspect)")
FAR = ("tan(sal)*(max_elev - start_elev)", "(max_elev - start_elev)/tan(sal)")
AREA = ("*cos(slope[ny][nx]));", "*cos(slope[ny][nx])) / cos(slope[ny][nx]);")
DIM = ("*cos(slope[ny][nx]));", "*cos(slope[ny][nx])) * 0.91;")
NEAREST = ("sinesolaraltitude / 11.47)", "sinesolaraltitude / 11.47 + 0.5)")
NEAREST_MEAN = ("(unsigned char)temp[k]", "(unsigned char)(temp[k] + 0.5)")
CHANGES = {"pnnl": (), "slope": (OPEN,), "ridges": (LEVEL,),
           "flat": (LEVEL, OPEN), "sky": (LEVEL, OPEN),
           "mended": (TURN, FAR), "mended_area": (TURN, FAR, AREA),
           "mended_all": (TURN, FAR, AREA, NEAREST),
           "dim": (LEVEL, OPEN, DIM)}
CHANGES_IN_THE_MEAN = {"mended_all": (NEAREST_MEAN,)}
WITH_THE_SKY = ("pnnl", "sky", "mended", "mended_area", "mended_all")
MAPS = (*CHANGES, "own")
FLAT = 255 / 11.47          # flat ground in a map (MakeLocalMetData.c:208)
SAME_MAPS = 0.1             # %, cells of PNNL's maps that may be others

# DHSVM as it would be if it used the map of the sky (InitMetMaps.c:73-86),
# and the sets of maps with which it runs
KEPT = (("ShadowMap, SkyViewMap);\n\n    if (!((*SkyViewMap)",
         "ShadowMap, SkyViewMap);\n    else {\n    if (!((*SkyViewMap)"),
        ("    if (Options->WindSource == MODEL)",
         "    }\n    if (Options->WindSource == MODEL)"))
SKY = {"flat_sky": "flat", "mended_all_sky": "mended_all", "own_sky": "own"}
CHANGED_DHSVM = RUNS / "shading_dhsvm" / "build/DHSVM/sourcecode/DHSVM"

SIZES = (0, 1, 10, 30, 100, np.inf)     # km2, the land of a reach
OTHER = 20                  # %, a change of the flow in May to count
LIKE = 0.9                  # an efficiency of the daily flow to count


class Way(NamedTuple):
    """How the year is run."""

    clock: str
    old_snow: str
    maps: str

    def run(self, year):
        """The name of its folder."""
        return "_".join(("shading", *self, str(year)))

    def years(self):
        """How often it runs."""
        return {"pnnl": (1, 2, 3), "none": (1, 2, 3), "sky": (1,),
                "flat_sky": (1,)}.get(self.maps, (1, 2))


WAYS = [Way(*way) for way in product(("late", "right"), ("yes", "no"),
                                     ("pnnl", "none"))]
WAYS += [Way("right", "no", maps) for maps in (*MAPS, *SKY)
         if maps != "pnnl"]
RUN = [(way, year) for way in WAYS for year in way.years()]
EVERY_REACH = [(Way("right", "no", maps), 2)
               for maps in ("none", "mended_all", "own")]
IN_T18 = {Way("late", "yes", "pnnl"): "present",
          Way("late", "yes", "none"): "no_shadows",
          Way("late", "no", "none"): "no_old_snow",
          Way("right", "yes", "none"): "no_shadows_end"}


# ------------------------- what the runs read --------------------------
def empty(folder):
    shutil.rmtree(folder, ignore_errors=True)
    folder.mkdir(parents=True)
    return folder


def write_weather(folder):
    """PNNL's tables with every stamp one step earlier, from the start on."""
    for path in sorted((CHI / "LivnehForcing").iterdir()):
        lines = []
        for line in path.read_text().splitlines():
            stamp, numbers = line.split(maxsplit=1)
            time = datetime.strptime(stamp, "%m/%d/%Y-%H") - STEP
            if time >= START:
                lines.append(f"{time:%m/%d/%Y-%H} {numbers}")
        (folder / path.name).write_text("\n".join(lines) + "\n")


def write_state(folder):
    """PNNL's first state with no snow in the basin."""
    for path in (CHI / "modelstate").glob(f"*.State.{START_TAG}*"):
        shutil.copy(path, folder)
    path, = folder.glob("Snow.State.*")
    mask = grid("mask.bin", "u1") > 0
    maps = np.fromfile(path, "<f4").reshape(-1, *mask.shape)
    maps[:, mask] = 0
    maps.tofile(path)


def entry(name):
    """A number in PNNL's INPUT file."""
    return re.search(rf"(?m)^{name}\s*=\s*(\S+)", BASELINE.read_text())[1]


def place():
    """The latitude, the longitude and the meridian of the clock."""
    return [float(entry(name)) for name in (
        "Center Latitude", "Center Longitude", "Time Zone Meridian")]


def reworded(path, changes):
    """The words of a program of PNNL with some of them changed."""
    words = path.read_text()
    for old, new in changes:
        if words.count(old) != 1:
            raise SystemExit(f"{path.name} does not have once: {old}")
        words = words.replace(old, new)
    return words


def build_changed_dhsvm():
    """DHSVM built once more, as wader's build_dhsvm.sh does it, with one
    thing changed: KEPT."""
    folder = empty(RUNS / "shading_dhsvm")
    shutil.copytree(DHSVM.parents[1] / "src", folder / "src",
                    ignore=shutil.ignore_patterns(".git"))
    path = folder / "src" / "DHSVM" / "sourcecode" / "InitMetMaps.c"
    path.write_text(reworded(path, KEPT))
    for command in (["cmake", "-S", "src", "-B", "build",
                     "-DCMAKE_BUILD_TYPE=Release", "-DDHSVM_USE_X11=OFF",
                     "-DDHSVM_USE_NETCDF=OFF"],
                    ["cmake", "--build", "build", "-j", "4"]):
        subprocess.run(command, cwd=folder, check=True, capture_output=True)


def make_maps(kind):
    """The maps of the shading as PNNL's monthly_shadow_bin.scr makes them:
    for the 15th of each month by the hour, then the mean of three hours, and
    the part of the sky, seen in eight directions."""
    folder = empty(RUNS / "shading_maps" / kind)
    if kind == "own":
        return own_maps(folder, grid("dem.bin", "<f4").astype(float), CELL,
                        place(), 8)
    size = [entry("Number of Rows"), entry("Number of Columns")]
    cell = entry("Grid spacing")

    def program(name, *given, changes=()):
        if not (folder / name).exists():
            (folder / f"{name}.c").write_text(
                reworded(PROGRAMS / f"{name}.c", changes))
            subprocess.run(["gcc", "-w", "-O1", f"{name}.c", "-o", name,
                            "-lm"], cwd=folder, check=True)
        subprocess.run([f"./{name}", *map(str, given)], cwd=folder,
                       check=True, stdout=subprocess.DEVNULL)
    dem = CHI / "input" / "dem.bin"
    for month in range(1, 13):
        program("make_shade_maps_bin", dem, "hourly", *size, cell,
                entry("Center Longitude"), entry("Center Latitude"),
                entry("Time Zone Meridian"), 2000, month, 15, 1,
                changes=CHANGES[kind])
        program("average_shadow_bin", "hourly", f"Shadow.{month:02d}.bin",
                24, 8, *size, changes=CHANGES_IN_THE_MEAN.get(kind, ()))
    if kind in WITH_THE_SKY:
        program("skyviewBin", dem, "SkyView.bin", 8, *size, cell)
    else:
        np.ones(grid("mask.bin", "u1").shape, "<f4").tofile(
            folder / "SkyView.bin")


def sun(month, lat, lon, meridian, turn=0):
    """Where the sun is on the 15th of a month, in the middle of every ten
    minutes of a clock: how far it points up, to the south and to the east.
    With a turn, as land sees it that was turned clockwise by so many
    degrees."""
    moments = (np.datetime64(f"2000-{month:02d}-15T00:05")
               + np.arange(0, 1440, 10).astype("m8[m]")
               - np.timedelta64(round(4 * meridian), "m"))
    angle, _, constant, swing, *_ = (
        np.squeeze(part) for part in _course(
            moments, timedelta(0), [lat], [lon]))
    tan, cos = np.tan(np.radians(lat)), np.cos(np.radians(lat))
    # the direction of the sun, from the two parts of its height
    to_south = swing * np.cos(angle) * tan - constant / tan
    to_east = -swing * np.sin(angle) / cos
    back = np.radians(turn)
    return (constant + swing * np.cos(angle),
            to_south * np.cos(back) - to_east * np.sin(back),
            to_east * np.cos(back) + to_south * np.sin(back))


def own_maps(folder, dem, cell, where, steps, part=...):
    """The maps without PNNL's programs, for the 15th of each month and so
    many steps of a day, and one of the sky, on this part of the DEM. The sun
    is that of casewright/sun.py in the middle of every ten minutes, the slope
    that between the neighbours on either side, and a ridge is looked for in
    steps of a cell up to the edge of the DEM."""
    south, east = np.gradient(dem, cell)
    here = np.indices(dem.shape) + 0.5
    size = np.reshape(dem.shape, (2, 1, 1))

    def light(up, to_south, to_east):
        """What comes from there to a square metre of the map: none where a
        ridge is in the way."""
        across, free = np.hypot(to_south, to_east), np.ones(dem.shape, bool)
        towards = np.reshape((to_south, to_east), (2, 1, 1)) / across
        for step in range(1, 1 + int(np.ptp(dem) * across / up / cell)):
            there = here + step * towards
            look = free & ((there >= 0) & (there < size)).all(0)
            if not look.any():
                break
            row, column = there[:, look].astype(int)
            free[look] = dem[row, column] - dem[look] <= step * cell * (
                up / across)
        return free * np.maximum(up - to_south * south - to_east * east, 0)

    for month in range(1, 13):
        direct = np.zeros((steps, *dem.shape))
        flat = np.zeros((steps, 1, 1))
        for moment, (up, *along) in enumerate(zip(*sun(month, *where))):
            if up > 0:
                direct[moment * steps // 144] += light(up, *along)
                flat[moment * steps // 144] += up
        share = np.divide(direct, flat, out=direct, where=flat > 0)
        np.minimum(np.rint(share * FLAT), 255).astype("u1")[part].tofile(
            folder / f"Shadow.{month:02d}.bin")
    # 36 directions at each of 10 heights, all with as much light on flat
    # ground: the heights share out the square of the sine
    sky = sum(light(up, np.sqrt(1 - up**2) * np.cos(to),
                    np.sqrt(1 - up**2) * np.sin(to)) / up
              for up in np.sqrt(np.arange(0.05, 1, 0.1))
              for to in np.radians(np.arange(5, 360, 10))) / 360
    sky.astype("<f4")[part].tofile(folder / "SkyView.bin")


def input_file(way, year):
    """PNNL's INPUT file for a way to run the year. The paths are seen from
    the folder of the run; DHSVM cuts off a long one."""
    text = BASELINE.read_text()
    date = re.search(r"(?m)^State Date +1(?= *=)", text)[0]
    changed = {"Model End": f"{END - STEP:%m/%d/%Y-%H}",
               "Stream Network File": "../" + (
                   "shading_every_reach" if (way, year) in EVERY_REACH
                   else "shading_stream") + ".network.dat",
               "Output Directory": "output/",
               "Initial State Directory": "state/",
               "Number of Model States": 1, date: f"{END:%m/%d/%Y-%H}"}
    if way.clock == "right":
        changed["Met File Path"] = "../shading_weather/"
    if way.maps == "none":
        changed["Shading"] = "FALSE"
    elif way.maps != "pnnl":
        maps = f"../shading_maps/{SKY.get(way.maps, way.maps)}/"
        changed["Shading data path"] = maps + "Shadow"
        changed["Skyview data path"] = maps + "SkyView.bin"
    return set_entries(text, changed)


def run_years(way):
    """Run the year two or three times in a row."""
    states = (RUNS / "shading_no_snow" if way.old_snow == "no"
              else CHI / "modelstate")
    tag = START_TAG
    for year in way.years():
        folder = empty(RUNS / way.run(year))
        (folder / "output").mkdir()
        (folder / "state").mkdir()
        for path in states.glob(f"*.State.{tag}*"):
            shutil.copy(path, folder / "state"
                        / path.name.replace(tag, START_TAG))
        (folder / "INPUT").write_text(input_file(way, year))
        program = CHANGED_DHSVM if way.maps in SKY else DHSVM
        with open(folder / "log", "w") as log:
            done = subprocess.run([str(program), "INPUT"], cwd=folder,
                                  stdout=log, stderr=subprocess.STDOUT)
        if done.returncode:
            raise SystemExit(f"DHSVM stopped, see {folder / 'log'}")
        print(f"{folder.name} is done", flush=True)
        states, tag = folder / "output", END_TAG


# --------------------------- what they give ----------------------------
def flows(run, points=POINTS):
    """The flow at the outlet and the three reaches, m3 in each step."""
    stamps, found = streamflow(run)
    return pd.DataFrame(
        {point: found[name] for point, name in points.items()},
        pd.to_datetime(stamps, format="%m.%d.%Y-%H:%M:%S"))


def means(run):
    """What DHSVM writes of the whole basin in each step (the columns are
    named in MassBalance.c:90-106)."""
    head, *lines = (RUNS / run / "output" / "Mass.Balance"
                    ).read_text().splitlines()
    rows = [line.split() for line in lines]
    return pd.DataFrame(
        [[float(value) for value in row[1:]] for row in rows],
        pd.to_datetime([row[0] for row in rows], format="%m/%d/%Y-%H:%M:%S"),
        head.split()[1:])


def printed(run):
    """The water balance that DHSVM prints at the end of a run, mm."""
    text = (RUNS / run / "output" / "Mass.Final.Balance").read_text()
    return {name.strip(): float(value) for name, value in re.findall(
        r"(?m)^\s*(\S[^.\n]*?)\s*\.{2,}\s+(\S+)$", text)}


def rounded(value, digits=1):
    """A number for a table; 0 without a sign."""
    return round(float(value), digits) + 0.0


def checks(run, wanted):
    """What every run must have: a record for each of these steps, no number
    that is none, and a small error in its water balance."""
    return {
        "every_step": "yes" if means(run).index.equals(wanted) else "no",
        "files_with_nan": sum(
            bool(re.search(r"(?i)\b-?(nan|inf)\b", path.read_text()))
            for path in (RUNS / run / "output").iterdir()
            if path.suffix != ".bin"),
        "mass_error_mm": printed(run)["Mass Error (mm)"]}


def unsound(row):
    return (row["every_step"] != "yes" or row["files_with_nan"]
            or abs(row["mass_error_mm"]) > BROKEN)


def run_row(way, year):
    run = way.run(year)
    steps, said = means(run), printed(run)
    snow = 1000 * steps["Swq"]
    state = np.fromfile(RUNS / run / "state" / f"Snow.State.{START_TAG}.bin",
                        "<f4").reshape(-1, *grid("mask.bin", "u1").shape)
    # the water of the snow is the third map (StoreModelState.c:287)
    first = state[2][grid("mask.bin", "u1") > 0].astype(float).mean()
    return {
        **way._asdict(), "year": year,
        **checks(run, pd.date_range(START, END - STEP, freq=STEP)),
        "precipitation_mm": rounded(said["Precip/Inflow"]),
        "evapotranspiration_mm": rounded(said["ET"]),
        "from_the_snow_to_the_air_mm": rounded(-said["SnowVaporFlux"]),
        "to_channels_mm": rounded(said["ChannelInt"]),
        "stored_mm": rounded(said["Storage Change"]),
        "snow_at_the_start_mm": rounded(1000 * first),
        "snow_at_the_end_of_may_mm": rounded(snow["1971-05"].iloc[-1]),
        "snow_at_the_end_mm": rounded(said["Final SWQ"]),
        "shortwave_w_m2": rounded(steps["PixelShortIn"].mean())}


def percent(value, reference):
    return rounded(100 * (value / reference - 1), 2)


def change(new, old):
    """How a flow differs from another, as in t12_soil.py."""
    cold = new.index.month.isin(WINTER)
    a, b = (flow.resample("D").sum() for flow in (new, old))

    def top(flow):
        return flow[flow >= flow.quantile(0.99)].sum()
    return {"all_pct": percent(new.sum(), old.sum()),
            "nov_mar_pct": percent(new[cold].sum(), old[cold].sum()),
            "low_flow_day_pct": percent(a.quantile(0.05), b.quantile(0.05)),
            "highest_1pct_steps_pct": percent(top(new), top(old)),
            "nse_daily": round(float(
                1 - ((a - b)**2).sum() / ((b - b.mean())**2).sum()), 3)}


def flow_rows():
    """The runs without the maps against those with them: a table of the year
    and one of the months."""
    whole, months = [], []
    for way, year in RUN:
        if way.maps != "none":
            new, old = (flows(one.run(year))[START + LEFT_OUT:]
                        for one in (way._replace(maps="none"), way))
            for point in POINTS:
                names = {**way._asdict(), "year": year, "point": point}
                whole.append({**names, **change(new[point], old[point])})
                a, b = (flow[point].groupby(flow.index.strftime("%Y-%m"))
                        .sum() for flow in (new, old))
                months.append({**names, **{month: percent(a[month], b[month])
                                           for month in a.index}})
    return whole, months


def near_rows():
    """The runs with each other set of maps and without any against the one
    with all four changes."""
    def second(maps):
        return flows(Way("right", "no", maps).run(2))[START + LEFT_OUT:]
    right, rows = second("mended_all"), []
    for maps in ("none", *MAPS, *SKY):
        if maps not in ("mended_all", "sky", "flat_sky"):
            new = second(maps)
            rows += [{"maps": maps, "point": point,
                      **change(new[point], right[point]),
                      "may_pct": percent(new[point]["1971-05"].sum(),
                                         right[point]["1971-05"].sum())}
                     for point in POINTS]
    return rows


def month_rows(way, year):
    """The flow, the snow and the evapotranspiration of each month."""
    run, area = way.run(year), (grid("mask.bin", "u1") > 0).sum() * KM2
    steps = means(run)
    flow = flows(run)["outlet"] / area / 1000       # m3 to mm of the basin
    flow = flow.groupby(flow.index.strftime("%Y-%m")).sum()
    return [{**way._asdict(), "year": year, "month": month,
             "flow_mm": rounded(flow[month]),
             "snow_at_the_end_mm": rounded(1000 * part["Swq"].iloc[-1]),
             "evapotranspiration_mm": rounded(1000 * part["TotalET"].sum())}
            for month, part in steps.groupby(steps.index.strftime("%Y-%m"))]


def day_table():
    """The flow of each day at the outlet in the second year of each way,
    m3/s. A step counts for the day that DHSVM gives it."""
    days = pd.DataFrame({"_".join(way): flows(way.run(2))["outlet"][
        START + LEFT_OUT:].resample("D").mean() / STEP.total_seconds()
        for way in WAYS if 2 in way.years()}).round(3)
    return days.rename_axis("date").reset_index()


def light_rows():
    """The mean of the basin of what is in each set of maps."""
    mask = grid("mask.bin", "u1") > 0
    rows = []
    for kind, month in product(MAPS, range(1, 13)):
        folder = RUNS / "shading_maps" / kind
        maps = np.fromfile(folder / f"Shadow.{month:02d}.bin", "u1"
                           ).reshape(-1, *mask.shape)[:, mask]
        sky = np.fromfile(folder / "SkyView.bin", "<f4").reshape(mask.shape)
        rows.append({"maps": kind, "month": month, **{
            f"from_{START + step * STEP:%H}_h": rounded(share, 3)
            for step, share in enumerate(maps.mean(1) / FLAT)},
            "sky": rounded(sky[mask].mean(), 3)})
    return rows


def light_of_a_day(folder, month, where, steps, shape):
    """What the maps of a month multiply the direct light of a day by, if the
    sky is clear: 1 for flat, open ground."""
    height = np.maximum(sun(month, *where)[0], 0).reshape(steps, -1).sum(1)
    maps = np.fromfile(folder / f"Shadow.{month:02d}.bin", "u1"
                       ).reshape(steps, *shape)
    return np.average(maps, 0, height) / FLAT


def gathered(value):
    """What a map adds up to over the land of each reach: the cells whose
    water DHSVM's own directions lead to it or to a reach above it, as in
    t18_end_to_end.py. Reaches in one cell share its water by their length
    (channel_grid.c:498-516)."""
    mask = grid("mask.bin", "u1") > 0
    pieces = pd.DataFrame(
        [(int(f[1]) * mask.shape[1] + int(f[0]), int(f[2]), float(f[3]))
         for _, f in records(CHI / "input" / "stream.map.dat")],
        columns=["cell", "reach", "length"])
    ends = dhsvm_targets(grid("dem.bin", "<f4"), mask, CELL)
    ends[pieces.cell] = pieces.cell
    for _ in range(ends.size.bit_length()):     # more steps than cells
        ends = ends[ends]
    water = np.bincount(ends[mask.ravel()], value[mask], ends.size)
    part = pieces.length / pieces.groupby("cell").length.transform("sum")
    own = (part * water[pieces.cell]).groupby(pieces.reach).sum()
    below = {int(f[0]): int(f[5]) for _, f in records(
        CHI / "input" / "stream.network.dat")}
    found = pd.Series(0.0, sorted(below))
    for reach, amount in own.items():
        while reach in below:
            found[reach] += amount
            reach = below[reach]
    return found


def reach_table():
    """Every reach in the second year without the maps against that with each
    of the two sets that keep the light."""
    mask = grid("mask.bin", "u1") > 0
    names = {int(f[0]): line.split('"')[1] for line, f in records(
        RUNS / "shading_every_reach.network.dat")}
    (none, year), *others = EVERY_REACH
    new = flows(none.run(year), names)[START + LEFT_OUT:]
    land = gathered(np.ones(mask.shape))
    rows = []
    for way, year in others:
        old = flows(way.run(year), names)[START + LEFT_OUT:]
        light = gathered(light_of_a_day(
            RUNS / "shading_maps" / way.maps, 5, place(), 8, mask.shape)
            ) / land
        for reach in land.index:
            row = change(new[reach], old[reach])
            del row["low_flow_day_pct"]         # a small one can be dry
            rows.append({
                "maps": way.maps, "reach": reach,
                "km2": rounded(land[reach] * KM2, 3),
                "light_in_may": rounded(light[reach], 3), **row,
                "may_pct": percent(new[reach]["1971-05"].sum(),
                                   old[reach]["1971-05"].sum())})
    return pd.DataFrame(rows)


def short_rows(reaches):
    """What that table comes to for the reaches of like size."""
    rows = []
    for maps, (least, most) in product(
            reaches.maps.unique(), zip(SIZES, SIZES[1:])):
        own = reaches[(reaches.maps == maps) & (reaches.km2 >= least)
                      & (reaches.km2 < most)]
        may, light = own.may_pct, own.light_in_may
        rows.append({
            "maps": maps, "from_km2": least, "to_km2": most,
            "reaches": len(own), "may_more": int((may > OTHER).sum()),
            "may_less": int((may < -OTHER).sum()),
            "nse_low": int((own.nse_daily < LIKE).sum()),
            **{f"{name}_{part}": rounded(own[f"{name}_pct"].quantile(part))
               for name in ("all", "nov_mar", "may", "highest_1pct_steps")
               for part in (0, 0.1, 0.9, 1)},
            "may_least_light": rounded(
                may[light <= light.quantile(0.25)].median()),
            "may_most_light": rounded(
                may[light >= light.quantile(0.75)].median())})
    return rows


def other_cells():
    """How many cells of the example's maps PNNL's programs make otherwise,
    %, the most in one file."""
    most = 0
    for path in (RUNS / "shading_maps" / "pnnl").glob("S*.bin"):
        kind = "<f4" if path.name == "SkyView.bin" else "u1"
        made, given = (np.fromfile(one, kind) for one in (
            path, CHI / "input" / "shadow" / path.name))
        most = max(most, 100 * (made != given).mean())
    return most


def tables():
    (whole, by_month), reaches = flow_rows(), reach_table()
    return {"reaches": reaches, "reaches_in_short": short_rows(reaches),
            "runs": [run_row(way, year) for way, year in RUN],
            "flow_change": whole, "flow_change_monthly": by_month,
            "against_mended_all": near_rows(),
            "months": [row for way, year in RUN
                       for row in month_rows(way, year)],
            "flow_by_day": day_table(), "light": light_rows()}


def failures(made):
    """The criteria that are not met, one line for each."""
    wrong = [f"{'_'.join(map(str, list(row.values())[:4]))}: {row}"
             for row in made["runs"] if unsound(row)]
    record = pd.read_csv(T18 / "water_balance.csv").set_index(["run", "pass"])
    off = {}
    for way, name in IN_T18.items():
        for year, number in zip(way.years(), ("first", "second", "third")):
            if (name, number) in record.index:
                then, now = record.loc[(name, number)], printed(way.run(year))
                off[name, number] = max(
                    abs(now[key] - then[column]) for key, column in {
                        "Initial Storage": "initial_storage_mm",
                        "Final Storage": "final_storage_mm",
                        "Final SWQ": "final_snow_mm", "ET": "et_mm",
                        "ChannelInt": "to_channels_mm"}.items())
    print(f"\n{len(off)} runs are in the record of T18, too; the water "
          f"balances differ by {max(off.values()):.3f} mm at most")
    wrong += [f"{run}: {most:.3f} mm from the record of T18"
              for run, most in off.items() if most > SAME]
    others = other_cells()
    print(f"PNNL's programs make its 12 maps and that of the sky again, with "
          f"{others:.3f}% of the cells of one of them others at most")
    if others > SAME_MAPS:
        wrong.append("the maps are not those of the example")
    sky, flat_sky, flat = ({path.name: path.read_bytes() for path in (
        RUNS / Way("right", "no", maps).run(1) / "output").iterdir()}
        for maps in ("sky", "flat_sky", "flat"))
    for other, words in ((sky, "with the map of the sky"),
                         (flat_sky, "changed so that it would use that map")):
        print(f"with 1 in place of the map of the sky and {words} DHSVM "
              f"writes {sum(other[name] == flat[name] for name in flat)} of "
              f"{len(flat)} files the same")
        if other != flat:
            wrong.append(f"DHSVM writes other files {words}")
    known = pd.read_csv(T18 / "reaches.csv").query(
        "basin == 'chiwawa' and engine == 'pyflwdir'").set_index("reach").km2
    land = made["reaches"].groupby("reach").km2.agg(["min", "max"])
    apart = land.sub(known, axis=0).abs().max().max()
    print(f"the land of the {len(land)} reaches is that in the record of T18, "
          f"within {apart:.3f} km2")
    if len(land) != len(known) or not apart < SAME_LAND:
        wrong.append("the land of the reaches is not that of T18")
    return wrong


def main():
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--write", type=Path, metavar="FOLDER")
    args = parser.parse_args()

    write_weather(empty(RUNS / "shading_weather"))
    write_state(empty(RUNS / "shading_no_snow"))
    network = CHI / "input" / "stream.network.dat"
    add_save(network, RUNS / "shading_stream.network.dat", INTERIOR)
    add_save(network, RUNS / "shading_every_reach.network.dat", {
        int(f[0]): f"r{f[0]}" for _, f in records(network)} | INTERIOR)
    build_changed_dhsvm()
    with ThreadPoolExecutor(4) as pool:
        list(pool.map(make_maps, MAPS))
        list(pool.map(run_years, WAYS))

    made = tables()
    for name, rows in made.items():
        table = pd.DataFrame(rows)
        if len(table) < 50:
            print(f"\n{name}\n" + table.to_string(index=False))
        if args.write:
            args.write.mkdir(parents=True, exist_ok=True)
            table.to_csv(args.write / f"{name}.csv", index=False,
                         lineterminator="\n")
    wrong = failures(made)
    print("\n".join(wrong) or "all criteria are met")
    return 1 if wrong else 0


if __name__ == "__main__":
    sys.exit(main())
