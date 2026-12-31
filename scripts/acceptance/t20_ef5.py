"""The input of EF5 on Camp Branch, by the limits of issue #74 (T20).

    python scripts/acceptance/t20_ef5.py EF5 WORK [--write FOLDER]

EF5 is the program built from chrimerss/EF5 at ac5b513, WORK a folder that
the script may fill, about 1 GB. GRASS must be installed. The first time needs
the network: AORC, SOLUS100 and Annual NLCD are fetched, about 2 GB, and what
the case needs of them, 22 MB, stays in WORK/cache.

`casewright build` writes the input for the water year 2017, 8,760 steps of an
hour, from the boundary and the DEM on, and EF5 runs in the folder as it is.
crest_again.py, which uses nothing of casewright, says what EF5 should make
of the case. Each routing engine has a case whose parameters are `derived`.
All of its runoff goes into the interflow. A third case, `given`, has numbers
and rasters of a user, among them one that is impervious in part, so that
water runs over the ground as well.

Criteria, for the three cases:

1. The log of EF5 has no error, no warning and no missing file and walks
   every cell of the basin; missingQPE is 0; there is a row for every step.
2. The grids of precipitation and evapotranspiration that EF5 writes out are
   those of the second program within 0.00001 mm/h, in every cell and step,
   and their means in the table of the outlet within 0.006 mm/h.
4. The soil water of the table is that of the second program within 0.02% of
   wm in every step, the fast and the slow flow within 0.0005 of their unit.
5. What flows out and what is left on the ground, in the interflow store and
   in the channels add up to the runoff of the second program within 0.1%.
6. EF5's channel cells are those of the network.
8. A run in two halves, the second from the state of the first, has the
   discharge of the whole run as printed, at the outlet and every reach.
9. A second build writes the same files, but for the time of writing and the
   name of its folder.
10. The interflow that is in every cell at the end is that of the second
   program within 0.5%, of 0.1 mm at least. That program moves it by Darcy's
   equation, and in `given` by EF5's rule for `under` and `leaki`.

And with some days:

3. One hour of rain in a station file that is not in UTC is in the step that
   holds it and in no other, for steps of 1 h and of 3 h.
7. Mistakes made on purpose: the check names the file, and run_ef5 does not
   start EF5. Beside it stands what EF5 itself does with each. And a folder
   that was moved to a path with a space gives the same tables.

Besides, without a limit: what the means of the weather over some hours do to
the evapotranspiration of the year; how much interflow EF5 has in cells whose
soil could not hold it; and how much of the interflow that comes into the
channels has formed in their own cells, in all steps and in the 1% of them in
which most of it comes.

cases.csv, forcing.csv, balance.csv, hour_of_rain.csv, mistakes.csv and
evapotranspiration.csv. Exit status 1 if a criterion fails. About 4 minutes
on 4 cores.
"""

import argparse
import csv
import json
import os
import re
import shutil
import struct
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timedelta
from functools import partial
from pathlib import Path

import numpy as np
import pandas as pd
import rasterio
import yaml
from rasterio.transform import from_origin

HERE = Path(__file__).resolve().parent
TESTS = HERE.parents[1] / "tests"
sys.path[:0] = [str(HERE), str(TESTS)]

from crest_again import Case, water_balance, water_left  # noqa: E402
from test_standard_case import same  # noqa: E402

from casewright.config import template_text  # noqa: E402
from casewright.ef5.check import check_inputs, check_log, run_ef5  # noqa: E402
from casewright.ef5.grids import COMPRESSION, tiff_tags  # noqa: E402
from casewright.ef5.terrain import EF5Error  # noqa: E402
from casewright.standard_case import read_case  # noqa: E402

FIXTURES = TESTS / "fixtures" / "camp_branch"
START, MIDDLE, END = (datetime(2016, 10, 1, 5), datetime(2017, 3, 17, 5),
                      datetime(2017, 10, 1, 5))
WET = datetime(2017, 4, 1, 5), datetime(2017, 4, 11, 5)     # ten days
LIMITS = {"grid mm/h": 1e-5, "table mm/h": 0.006, "soil water %": 0.02,
          "flow 0.001 mm/s": 0.0005, "balance %": 0.1, "interflow %": 0.5}
COLUMNS = ("flow", "observed", "precipitation", "pet", "soil_water",
           "groundwater", "fast", "slow", "base",
           "temperature", "swe")        # the last two with snow alone
DERIVED = dict.fromkeys(("wm", "b", "fc", "under", "leaki", "alpha", "beta",
                         "alpha0"), "derived") | {
    "im": 0, "ke": 1, "iwu": 50}
OVERLAND = {"deciduous_forest": 0.1, "mixed_forest": 0.1, "grassland": 0.17,
            "pasture": 0.17}        # Flamig et al. (2020), Table 5
CASES = ("pyflwdir", "grass", "given")


# ----------------------------- the cases -------------------------------
def configuration(work, folder, case, start=START, end=END, minutes=60):
    """The example of `casewright init` for Camp Branch and EF5."""
    data = yaml.safe_load(template_text())
    data["case"] = {"name": "camp_branch", "output_dir": str(folder / "out"),
                    "cache_dir": str(work / "cache")}
    data["basin"] = {"polygon": str(FIXTURES / "basin.geojson")}
    data["grid"] = {"crs": "EPSG:32617", "resolution": 28.15774009521518}
    data["dem"] = {"path": str(FIXTURES / "dem.tif"), "source": "3DEP",
                   "version": "2022-07-25", "licence": "public domain"}
    data["routing"] = {"channel_area_m2": 47571.5,
                       "engine": "grass" if case == "grass" else "pyflwdir"}
    data["channels"] = {"hydraulic_geometry": "appalachian_highlands"}
    data["vegetation"]["year"] = 2016
    data["period"] = {"start": start, "end": end, "timestep_minutes": minutes}
    settings = {"snow": "none", "start": "cold",
                "output": {"streamflow": "all"}}
    if case == "given":
        settings["parameters"] = {**given(work), "alpha0": 2.0}
    else:
        settings |= {"parameters": dict(DERIVED),
                     "overland_manning_n": OVERLAND}
    data["models"] = {"ef5": settings}
    return data


def given(work):
    """Parameters of a user: two rasters with cells of 100 m, wm in cm and
    the impervious share, and numbers."""
    return {"wm": {"path": str(work / "wm_cm.tif"), "factor": 10},
            "im": {"path": str(work / "impervious.tif"), "factor": 100},
            "b": 0.4, "ke": 0.85, "fc": 0.8, "iwu": 30, "under": 0.004,
            "leaki": 0.6, "alpha": 1.5, "beta": 0.7}


def write_rasters(work):
    """Smooth hills from 5 to 25 cm, and a share from 0 to 0.2 that is 0 in
    every third column."""
    row, col = np.mgrid[:60, :60]
    hills = 15 + 10 * np.sin(row / 5) * np.cos(col / 7)
    share = np.where(col % 3 == 0, 0, 0.1 + 0.1 * np.sin(row / 3 + col))
    for name, values in (("wm_cm", hills), ("impervious", share)):
        with rasterio.open(
                work / f"{name}.tif", "w", driver="GTiff", dtype="float32",
                count=1, height=60, width=60, crs="EPSG:32617",
                transform=from_origin(265000, 3898000, 100, 100)) as dst:
            dst.write(values.astype("float32"), 1)


def build(folder, data):
    """Run `casewright build`; return the folder for EF5."""
    shutil.rmtree(folder, ignore_errors=True)
    folder.mkdir(parents=True)
    path = folder / "case.yaml"
    path.write_text(yaml.safe_dump(data))
    done = subprocess.run([sys.executable, "-m", "casewright", "build", path],
                          capture_output=True, text=True)
    if done.returncode:
        raise SystemExit(f"{path}: casewright build failed\n{done.stderr}")
    (folder / "said.txt").write_text(done.stdout)
    return folder / "out" / "ef5"


def table(folder):
    """What EF5 wrote for the outlet."""
    found = pd.read_csv(folder / "output" / "ts.outlet.crest.csv",
                        index_col=0, parse_dates=True)
    found.columns = COLUMNS[:found.shape[1]]
    return found


def discharge(folder):
    """The discharge of every gauge, as printed."""
    found = pd.read_csv(folder / "output" / "discharge.csv", header=None,
                        dtype=str, names=["time", "gauge", "flow"])
    return found.pivot(index="time", columns="gauge", values="flow")


def another(folder, new, *linked):
    """A copy of a folder for EF5, with links for the parts ``linked``."""
    shutil.rmtree(new, ignore_errors=True)
    new.mkdir(parents=True)
    for part in folder.iterdir():
        if part.name in linked:
            (new / part.name).symlink_to(part)
        elif part.name in ("output", "states"):
            (new / part.name).mkdir()
        elif part.is_dir():
            shutil.copytree(part, new / part.name)
        elif part.name == "control.txt":
            shutil.copy(part, new)
    return new


# ------------------------- a year, criteria 1 to 6 ---------------------
def year(ef5, work, name):
    """Build a case, run it, and compare it with the second program."""
    folder = build(work / name, configuration(work, work / name, name))
    log = run_ef5(ef5, folder / "control.txt")
    case = Case(folder.parent / "standard_case")
    row, balance = compared(folder, log, case,
                            case.series("precipitation"))
    grass, his, turn = case.grass()
    return {"case": name, **row}, {
        "case": name, **balance,
        # besides the criteria: the method itself, at the places of AORC
        "evapotranspiration_again_off_mm": largest((grass - his)[~turn], 5),
        "hours_at_the_turn_of_day": round(float(turn.mean() * len(turn)), 1)}


def compared(folder, log, case, water, hours=1, each=1):
    """A finished run of EF5 beside the second program: criteria 1, 2 (the
    table), 4, 5, 6 and 10. ``water`` is what reaches the soil, mm/h, as
    (step, cell); a step has ``hours``, and ``each`` intervals of the weather.
    Returns two rows for the tables."""
    settings = yaml.safe_load((folder.parents[1] / "case.yaml").read_text())[
        "models"]["ef5"]["parameters"]
    made, totals, store = water_balance(
        water, case.rows("reference_evapotranspiration", each), hours,
        case.interflow(hours, settings["under"], settings["leaki"]),
        **case.numbers(settings, ("wm", "b", "im", "ke", "fc", "iwu")))
    found, wanted = table(folder), pd.DatetimeIndex(case.ends(each))
    end = f"{wanted[-1]:%Y%m%d_%H%M}"

    def of_the_run(key):
        """What EF5 gets, from its own files: these belong to criterion 5."""
        path = folder / "parameters" / f"{key}.tif"
        if not path.is_file():
            return settings[key]
        with rasterio.open(path) as src:
            return src.read(1)[case.inside].astype("float64")
    left, channel = water_left(
        case, folder / "states", end, hours, of_the_run("alpha"),
        0.6 if settings["beta"] == "derived" else settings["beta"],
        of_the_run("alpha0"))
    with rasterio.open(folder / "states" / f"kwr_IR_{end}.tif") as src:
        kept = src.read(1)[case.inside] * 3600.0 * hours
    after, own = case.next_cells()
    beside = own[after] & ~own
    off = 100 * (kept - store) / np.maximum(store, 0.1)
    area, cells_of_basin = case.size ** 2, int(case.inside.sum())
    runoff = float(totals.sum()) * area / 1000
    out = float(discharge(folder)["outlet"].astype(float).sum()) \
        * 3600 * hours
    room = 1000 * case.hillside()[1]
    # the interflow that came into the channels, and the steps with most of it
    formed_there, all_of_it = made[5:]
    high = np.argsort(-all_of_it)[:len(all_of_it) // 100]
    # what the build says of it before the run, and the second program
    said = re.search(r"mean rate, (\d+) of the \d+ cells",
                     (folder.parents[1] / "said.txt").read_text())
    said = int(said[1]) if said else 0
    assert abs(said - case.overfull(hours, settings["under"],
                                    settings["leaki"])) \
        <= 0.0001 * cells_of_basin, said
    walked, cells = re.search(r"Walked (\d+) \(out of (\d+)\)", log).groups()
    results = json.loads((folder / "output" / "results.json").read_text())
    unit = 3.6 * hours                  # mm in a step, of a flow in mm/ks
    return {
        "basin_cells": cells_of_basin,
        "walked": f"{walked} of {cells}",
        "missingQPE": results["missingQPE"],
        "steps": len(wanted), "rows": len(found),
        "rows_at_the_end_of_a_step": bool(found.index.equals(wanted)),
        "gauges": discharge(folder).shape[1],
        "network_cells": int(own.sum()), "channel_cells": int(channel.sum()),
        "channel_cells_are_the_network": bool((own == channel).all()),
        "cells_beside_a_channel": int(beside.sum()),
        "table_precipitation_off_mm_h": largest(found.precipitation - made[3]),
        "table_pet_off_mm_h": largest(found.pet - made[4]),
        "soil_water_off_pct": largest(found.soil_water - made[0]),
        "fast_flow_off": largest(found.fast - made[1] / unit),
        "slow_flow_off": largest(found.slow - made[2] / unit),
        "interflow_off_pct": largest(off, 4),
        "interflow_off_elsewhere_pct": largest(off[~beside], 4),
        "fast_flow_most": round(float(found.fast.max()), 4),
        "slow_flow_most": round(float(found.slow.max()), 4)}, {
        "precipitation_mm": round(float(made[3].sum()) * hours, 2),
        "evapotranspiration_of_grass_mm": round(
            float(made[4].sum()) * hours, 2),
        "fast_flow_mm": _mm(totals[0].sum(), case),
        "slow_flow_mm": _mm(totals[1].sum(), case),
        "outflow_mm": round(out / area / cells_of_basin * 1000, 2),
        **{f"{key}_mm": round(value / area / cells_of_basin * 1000, 3)
           for key, value in left.items()},
        "interflow_again_mm": round(float(store.mean()), 3),
        # EF5 has no limit to it; a soil has
        "interflow_most_mm": round(float(store.max()), 1),
        "cells_with_more_than_the_soil_holds": int((store > room).sum()),
        "the_build_says": said,
        "interflow_above_that_mm": round(
            float(np.maximum(store - room, 0).mean()), 3),
        # EF5 gives a channel all that forms in its own cells in one step
        **{f"interflow_from_channel_cells_{when}_pct": round(
            100 * formed_there[steps].sum() / all_of_it[steps].sum(), 1)
           for when, steps in (("all", slice(None)), ("highest", high))},
        "balance_off_pct": round(100 * abs(
            (out + sum(left.values())) / runoff - 1), 5)}


def long_steps(work):
    """The evapotranspiration of the year from means over some hours: the
    equation is one for hours."""
    case = Case(work / CASES[0] / "out" / "standard_case")
    year = {hours: float(case.grass(hours)[0].sum(axis=0).mean())
            for hours in (1, 2, 3, 4, 6, 12, 24)}
    return [{"step_h": hours, "evapotranspiration_of_grass_mm": round(mm, 1),
             "against_hours_pct": round(100 * (mm / year[1] - 1), 1)}
            for hours, mm in year.items()]


def largest(values, digits=6):
    return round(float(np.abs(values).max()), digits)


def _mm(total, case):
    return round(float(total) / int(case.inside.sum()), 2)


def grids(ef5, work, name):
    """The second build of a case, and what EF5 reads: it writes out its
    precipitation and its evapotranspiration for every step."""
    folder = build(work / f"{name}_again", configuration(
        work, work / f"{name}_again", name))
    new = another(folder, work / f"{name}_grids", "terrain", "precip", "pet",
                  "parameters")
    control = new / "control.txt"
    control.write_text(control.read_text().replace(
        "STYLE=SIMU", "STYLE=SIMU\nOUTPUT_GRIDS=precip|pet"))
    run_ef5(ef5, control)
    case = Case(folder.parent / "standard_case")
    row = {"case": name}
    for kind, of_the_case in (("precip", "precipitation"), (
            "pet", "reference_evapotranspiration")):
        wanted, off = case.series(of_the_case), 0
        for time, values in zip(pd.DatetimeIndex(case.ends()), wanted):
            with rasterio.open(new / "output" / f"{kind}.{time:%Y%m%d_%H%M}"
                               ".crest.tif") as src:
                off = max(off, np.abs(src.read(1)[case.inside]
                                      - values).max())
        row |= {f"{kind}_grids": len(list((new / "output").glob(
                    f"{kind}.*.tif"))),
                f"{kind}_most_mm_h": round(float(wanted.max()), 3),
                f"{kind}_off_mm_h": f"{off:.1e}"}
    shutil.rmtree(new)
    return row


# --------------------------- criteria 8 and 9 --------------------------
def halves(ef5, work, name):
    """A run in two parts, the second from the state of the first."""
    flows, before = [], None
    for part, start, end in (("first", START, MIDDLE),
                             ("second", MIDDLE, END)):
        folder = work / f"{name}_{part}_half"
        data = configuration(work, folder, name, start, end)
        if before:
            settings = data["models"]["ef5"]
            settings["start"] = {"folder": str(before / "states")}
            del settings["parameters"]["iwu"]
        before = build(folder, data)
        run_ef5(ef5, before / "control.txt")
        flows.append(discharge(before))
    return pd.concat(flows)


def files_that_differ(one, two):
    """The files of two builds that are not the same, and how many files a
    build has. In the folder of the first EF5 has run since: its log, its
    results and its state are left out. The manifest and the network of the
    standard case hold the time at which they were written, and what the build
    said and the configuration that it read hold the name of the folder: of
    these everything else has to be the same."""
    def files(folder):
        found = {p.relative_to(folder) for p in folder.rglob("*")
                 if p.is_file()}
        return {p for p in found if p.parts[:2] not in (
            ("ef5", "ef5.log"), ("ef5", "output"), ("ef5", "states"))}

    def manifest(folder):
        found = json.loads((folder / "standard_case" / "manifest.json"
                            ).read_text())
        del found["created"], found["files"]["network.gpkg"]
        return found

    def rest(folder, name):
        text = (folder / name).read_bytes()
        return text if name not in named else text.replace(
            bytes(folder.parent), b"")
    dated = {Path("standard_case", name)
             for name in ("manifest.json", "network.gpkg")}
    named = {Path("build.txt"), Path("build.yaml")}
    names = files(one)
    differ = names ^ files(two)
    differ |= {name for name in names - differ - dated
               if rest(one, name) != rest(two, name)}
    if manifest(one) != manifest(two):
        differ.add(Path("standard_case", "manifest.json"))
    try:
        same(*(read_case(folder / "standard_case") for folder in (one, two)))
    except AssertionError:
        differ.add(Path("standard_case", "network.gpkg"))
    return sorted(map(str, differ)), len(names)


# ----------------------------- an hour of rain -------------------------
def station_case(work, name, minutes, air=None):
    """The weather of AORC at one place as a station file on the clock of
    Eastern Standard Time, with rain from 13 to 14 h of July 4 and at no
    other time: 18 to 19 h UTC. ``air`` gives the temperature of the hour that
    ends at a time of that clock. Returns the configuration and a folder for
    it."""
    folder = work / name
    data = configuration(work, folder, "pyflwdir",
                         datetime(2017, 7, 3, 5), datetime(2017, 7, 6, 5),
                         minutes)
    case = Case(work / "pyflwdir" / "out" / "standard_case")
    names = {"air_temperature": "degC", "wind_speed": "m s-1",
             "relative_humidity": '%', "shortwave": "W m-2",
             "longwave": "W m-2"}
    own = {name: case.series(name)[:, 0] for name in names}
    lines = []
    for i, end in enumerate(pd.DatetimeIndex(case.ends())):
        local = end - timedelta(hours=5)
        rain = 7.2 if local == datetime(2017, 7, 4, 14) else 0
        if air:
            own["air_temperature"][i] = air(local)
        lines.append(" ".join([f"{local:%m/%d/%Y-%H:%M}", *(
            f"{own[name][i]:.4f}" for name in names), str(rain)]))
    path = work / f"{name}.txt"
    path.write_text("\n".join(lines) + "\n")
    data["forcing"] = {
        "form": "stations", "utc_offset_hours": -5, "stamp": "end",
        "wind_height_m": 10,
        "stations": [{"name": "valley", "x": 268520, "y": 3894494,
                      "elevation_m": 830, "path": str(path)}],
        "columns": [{"time": "%m/%d/%Y-%H:%M"}, *(
            {name: units} for name, units in names.items()),
            {"precipitation": "mm"}]}
    return data, folder


def hour_of_rain(ef5, work, minutes):
    """In which step that hour is."""
    data, folder = station_case(work, f"rain_{minutes}", minutes)
    found = build(folder, data)
    run_ef5(ef5, found / "control.txt")
    rain = table(found).precipitation
    wet, step = rain[rain > 0], timedelta(minutes=minutes)
    return {"step_h": minutes // 60, "rain_mm": 7.2,
            "from_utc": "2017-07-04 18:00", "to_utc": "2017-07-04 19:00",
            "steps": len(rain), "steps_with_rain": len(wet),
            "that_step_from": f"{wet.index[0] - step:%Y-%m-%d %H:%M}",
            "to": f"{wet.index[0]:%Y-%m-%d %H:%M}",
            "mm_in_it": round(float(wet.sum()) * minutes / 60, 2)}


# ------------------------------- mistakes ------------------------------
def change(path, values=lambda v: v, **profile):
    """Write a grid again with other numbers or in another form."""
    with rasterio.open(path) as src:
        numbers, form = src.read(1), dict(src.profile)
    for key in ("blockxsize", "blockysize", "tiled", "interleave"):
        form.pop(key, None)
    form.update(profile)
    with rasterio.open(path, "w", **form) as dst:
        dst.write(values(numbers).astype(form["dtype"]), 1)


def without(rows=None, nodata=-9999):
    """No data in the first rows, or in one cell of the basin."""
    def changed(values):
        values = values.copy()
        if rows:
            values[:rows] = nodata
        else:
            values[tuple(np.argwhere(values != nodata)[2000])] = nodata
        return values
    return changed


def every(kind, how, **profile):
    def made(folder):
        for path in (folder / kind).iterdir():
            change(path, how, **profile)
    return made


def _elsewhere(folder):
    with rasterio.open(next((folder / "precip").iterdir())) as src:
        place = src.transform
    every("precip", lambda v: v, transform=from_origin(
        place.c + 500000, place.f, place.a, place.a))(folder)


def _spaced(folder):
    (folder / "precip").rename(folder / "rain and snow")
    control = folder / "control.txt"
    control.write_text(control.read_text().replace("LOC=precip",
                                                   "LOC=rain and snow"))


def _unknown_compression(path):
    """The same bytes with another number in the tag for the compression."""
    data = bytearray(path.read_bytes())
    at = data.index(struct.pack("<2HI", COMPRESSION, 3, 1)) + 8
    data[at:at + 2] = struct.pack("<H", 65000)
    path.write_bytes(data)
    assert tiff_tags(path)[COMPRESSION] == 65000


WETTEST = "precip/precip_2017040315.tif"        # an hour with much rain
ONE = "one cell without a value, "
MISTAKES = {
    "precipitation over half of the basin": every("precip", without(38)),
    ONE + "in one grid of precipitation": lambda f: change(
        f / WETTEST, without()),
    ONE + "in one grid of evapotranspiration": lambda f: change(
        f / "pet" / "pet_2017040518.tif", without()),
    ONE + "in wm": lambda f: change(f / "parameters" / "wm.tif", without()),
    "precipitation 500 km further east": _elsewhere,
    "one file of precipitation missing": lambda f: (f / WETTEST).unlink(),
    "one file of evapotranspiration missing": lambda f: (
        f / "pet" / "pet_2017040518.tif").unlink(),
    "one file of precipitation in Float64": lambda f: change(
        f / WETTEST, dtype="float64"),
    "one file of precipitation in tiles": lambda f: change(
        f / WETTEST, tiled=True, blockxsize=16, blockysize=16),
    "one file of precipitation with PlanarConfiguration 2": lambda f: change(
        f / WETTEST, interleave="band"),
    "one file of precipitation in an unknown compression": lambda f:
        _unknown_compression(f / WETTEST),
    "wm in Float64": lambda f: change(f / "parameters" / "wm.tif",
                                      dtype="float64"),
    "wm with PlanarConfiguration 2": lambda f: change(
        f / "parameters" / "wm.tif", interleave="band"),
    "a path with a space": _spaced}


def mistake(ef5, work, name, good=None, how=None, states=None):
    """What the check says of a mistake, and what EF5 does with it. ``good``
    is the folder without it, ``states`` one with the state at the start."""
    good = good or work / "wet" / "out" / "ef5"
    folder = another(good, work / "mistakes" / name.replace(" ", "_"))
    if states:
        shutil.copytree(states, folder / "states", dirs_exist_ok=True)
    (how or MISTAKES[name])(folder)
    said = check_inputs(folder / "control.txt")
    try:
        run_ef5(ef5, folder / "control.txt")
        refused = False
    except EF5Error as exc:
        refused = "was not started" in str(exc) \
            and not (folder / "ef5.log").exists()
    done = subprocess.run([ef5, "control.txt"], cwd=folder, text=True,
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    row = {"mistake": name, "the_check": "; ".join(said),
           "ef5_not_started": refused, "ef5_status": done.returncode,
           "its_log": "; ".join(re.sub(r"\x1b\[[\d;]*m", "", line)
                                for line in check_log(done.stdout)) or "-"}
    right, results = table(good), folder / "output" / "results.json"
    row["missingQPE"] = json.loads(results.read_text())["missingQPE"] \
        if results.is_file() else "no results.json"
    try:
        wrong = table(folder)
    except (FileNotFoundError, pd.errors.EmptyDataError):
        wrong = right[:0]
    row["rows"] = len(wrong)
    if len(wrong) == len(right):
        flow = [float(discharge(f)["outlet"].astype(float).sum())
                for f in (folder, good)]
        rain = [float(t.precipitation.sum()) for t in (wrong, right)]
        row |= {"rain_pct_of_the_right": round(100 * rain[0] / rain[1], 2),
                "outflow_pct": round(100 * flow[0] / flow[1], 3),
                "soil_water_off_pct": round(float(np.abs(
                    wrong.soil_water - right.soil_water).max()), 2)}
    return row


def moved(ef5, work):
    """The folder in a place whose path has a space."""
    good = work / "wet" / "out" / "ef5"
    new = another(good, work / "a new place" / "ef5")
    run_ef5(ef5, new / "control.txt")
    return all((good / "output" / name).read_bytes()
               == (new / "output" / name).read_bytes()
               for name in ("ts.outlet.crest.csv", "discharge.csv"))


# -------------------------------- all ----------------------------------
def problems_of(rows, reads, balances, rains, wrong):
    """What is not within the limits."""
    found = []

    def need(what, good):
        if not good:
            found.append(what)
    for row in rows:
        name = row["case"]
        need(f"1, {name}: EF5 did not run every step", (
            row["missingQPE"] == 0 and row["rows"] == row["steps"] == 8760
            and row["rows_at_the_end_of_a_step"]
            and row["walked"] == "{0} of {0}".format(row["basin_cells"])))
        need(f"2, {name}: the table", max(
            row["table_precipitation_off_mm_h"],
            row["table_pet_off_mm_h"]) <= LIMITS["table mm/h"])
        need(f"4, {name}: the soil water",
             row["soil_water_off_pct"] <= LIMITS["soil water %"])
        need(f"4, {name}: the flow", max(
            row["fast_flow_off"], row["slow_flow_off"])
            <= LIMITS["flow 0.001 mm/s"])
        need(f"6, {name}: the channel cells",
             row["channel_cells_are_the_network"])
        need(f"10, {name}: the interflow",
             row["interflow_off_pct"] <= LIMITS["interflow %"])
        need(f"8, {name}: two halves are not the whole",
             row["two_halves_as_printed"])
        need(f"9, {name}: a second build differs: {row['files_that_differ']}",
             row["files_that_differ"] == 0)
    for row in reads:
        need(f"2, {row['case']}: the grids", all(
            float(row[f"{kind}_off_mm_h"]) <= LIMITS["grid mm/h"]
            and row[f"{kind}_grids"] == 8760 for kind in ("precip", "pet")))
    for row in balances:
        need(f"5, {row['case']}: the balance",
             row["balance_off_pct"] <= LIMITS["balance %"])
    for row in rains:
        need(f"3, steps of {row['step_h']} h: the hour of rain", (
            row["steps_with_rain"] == 1 and row["mm_in_it"] == row["rain_mm"]
            and row["that_step_from"] <= row["from_utc"]
            and row["to_utc"] <= row["to"]))
    for row in wrong:
        need(f"7, {row['mistake']}", row["the_check"]
             and row["ef5_not_started"])
    return found


def write(folder, name, rows):
    if folder:
        folder.mkdir(parents=True, exist_ok=True)
        keys = list(dict.fromkeys(key for row in rows for key in row))
        with open(folder / f"{name}.csv", "w", newline="") as file:
            writer = csv.DictWriter(file, keys, lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
    for row in rows:
        print(row, flush=True)


def main():
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("ef5", type=Path)
    parser.add_argument("work", type=Path)
    parser.add_argument("--write", type=Path, metavar="FOLDER")
    args = parser.parse_args()
    ef5, work = args.ef5.resolve(), args.work.resolve()
    work.mkdir(parents=True, exist_ok=True)
    os.environ["OMP_NUM_THREADS"] = "1"     # several run at a time
    write_rasters(work)
    with ProcessPoolExecutor(4) as pool:
        # the first build fetches what all of them need
        first = pool.submit(year, ef5, work, CASES[0])
        if not (work / "cache").exists():
            first.result()
        years = [first] + [pool.submit(year, ef5, work, name)
                           for name in CASES[1:]]
        wet = pool.submit(build, work / "wet", configuration(
            work, work / "wet", "pyflwdir", *WET))
        reads = [pool.submit(grids, ef5, work, name) for name in CASES]
        parts = [pool.submit(halves, ef5, work, name) for name in CASES]
        run_ef5(ef5, wet.result() / "control.txt")
        wrong = pool.map(partial(mistake, ef5, work), MISTAKES)
        elsewhere = pool.submit(moved, ef5, work)
        rows, balances = zip(*(item.result() for item in years))
        rains = pool.map(partial(hour_of_rain, ef5, work), (60, 180))
        reads = [item.result() for item in reads]
        for row, part in zip(rows, parts):
            name = row["case"]
            row["two_halves_as_printed"] = bool(part.result().equals(
                discharge(work / name / "out" / "ef5")))
            differ, count = files_that_differ(
                work / name / "out", work / f"{name}_again" / "out")
            row |= {"files": count,
                    "files_that_differ": "; ".join(differ) or 0}
        rains, wrong = list(rains), list(wrong)
        same = elsewhere.result()
    for name, found in (("cases", rows), ("forcing", reads),
                        ("balance", balances), ("hour_of_rain", rains),
                        ("mistakes", wrong),
                        ("evapotranspiration", long_steps(work))):
        write(args.write, name, found)
    failed = problems_of(rows, reads, balances, rains, wrong)
    if not same:
        failed.append("7: a path with a space changes the result")
    print("\n".join(["", *failed]) if failed else "\nall criteria are met")
    raise SystemExit(bool(failed))


if __name__ == "__main__":
    main()
