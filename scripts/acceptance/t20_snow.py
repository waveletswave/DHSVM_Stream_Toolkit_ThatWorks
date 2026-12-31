"""The snow of EF5, by the limits of issue #74 (T20).

    export CB_MET=/path/to/met_file.txt       # these five only for Chiwawa, as
    export CB_DHSVM=/path/to/DHSVM            # for t18_end_to_end.py. The file
    export CB_GDAL_PYTHON=/usr/bin/python3    # of CB_MET is not read
    export CB_WORK=~/camp_branch
    export CHI_WORK=~/chiwawa_ef5
    python scripts/acceptance/t20_snow.py EF5 WORK [BASIN ...]
                                          [--write FOLDER]

EF5 and WORK are those of t20_ef5.py; run that first, it fetches the data of
Camp Branch. BASIN is camp_branch or chiwawa; without one it takes both.

`casewright build` writes the input with `snow: snow17`, and EF5 runs in the
folder as it is. crest_again.py, which uses nothing of casewright, says what
EF5 should make of the case. Four cases of one year, from a cold start:

- `cold`: Camp Branch with the weather of AORC, but 10 degC colder, as a grid
  of the user. Hours. The parameters of the snow are those of the example.
- `cold_given`: the same in steps of 3 h, with rasters and numbers of a user
  for the snow and for the soil.
- `pyflwdir`, `grass`: Chiwawa with PNNL's weather of 13 places in steps of
  3 h, with its soil and its forest, and with each routing engine. The two
  melt factors are the middle of what the National Weather Service gives for
  coniferous forest.

Criteria, for each case:

1. The log of EF5 has no error, no warning and no missing file and walks
   every cell of the basin; missingQPE is 0; there is a row for every step.
2. The grids of precipitation, evapotranspiration and temperature that EF5
   writes out are those of the second program within 0.00001 mm/h and 0.0001
   degC, in every cell and step.
3. The water in the snow is that of the second program in every cell and
   step, within 0.02% of the most that the cell has in the year or 0.1 mm.
   The second program does not round its numbers, and EF5 has 4-byte numbers.
   So a cell may be further off where the same program with 4-byte numbers has
   the snow of EF5 to the last digit: there the rounding decides which way the
   equations go.
4. In every cell the precipitation of the run is what reached the soil, what
   is left in the snow, and what EF5 loses where snow gets ripe, within 0.01%.
5. The soil water of the table is that of the second program within 0.02% of
   wm in every step, the fast and the slow flow within 0.0005 of their unit;
   what flows out and what is left add up to the runoff within 0.1%; the
   interflow in every cell at the end is right within 0.5%, of 0.1 mm at
   least. As criteria 4, 5 and 10 of t20_ef5.py.
6. EF5's channel cells are those of the network.
8. A run in two halves with snow on the ground between them, the second from
   the state of the first, has the discharge of the whole run as printed.
9. A second build writes the same files, but for the time of writing and the
   name of its folder.

And with some days of Camp Branch:

7. Mistakes made on purpose: the check names the file, and run_ef5 does not
   start EF5. Beside it stands what EF5 itself does with each.
10. An hour of precipitation and frost in a station file that is not in UTC is
   snow in the step that holds it, for steps of 1 h and of 3 h.

snow_cases.csv, snow.csv, snow_balance.csv, snow_mistakes.csv and
hour_of_frost.csv. Exit status 1 if a criterion fails. No other script may use
CHI_WORK meanwhile.
"""

import argparse
import os
import shutil
import sys
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from datetime import UTC, datetime, timedelta
from functools import partial
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import netCDF4  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import rasterio  # noqa: E402
import yaml  # noqa: E402
from rasterio.transform import from_origin  # noqa: E402

import t20_ef5 as t20  # noqa: E402
from crest_again import Case, Rows, Snow, under_snow  # noqa: E402

from casewright.config import template_text  # noqa: E402
from casewright.ef5.check import run_ef5  # noqa: E402

LAPSE = -0.0065                         # degC/m
NAMES = "uadj", "mbase", "mfmax", "mfmin", "tipm", "nmf", "plwhc", "scf"
# The example has a deciduous forest; for one of conifers NWSRFS User Manual
# IV.2.2-SNOW-17 (2004) has mfmax 0.5 to 0.8 and mfmin 0.2 to 0.3, and tipm
# 0.1 to 0.2 where the snow is deep.
CONIFERS = {"uadj": 0.05, "mbase": 0, "mfmax": 0.65, "mfmin": 0.25,
            "tipm": 0.1, "nmf": 0.15, "plwhc": 0.04, "scf": 1}
LIMITS = {"grid mm/h": 1e-5, "grid degC": 1e-4, "snow %": 0.02,
          "snow mm": 0.1, "snow balance %": 0.01}
# EF5's names: of the output, of the files, and the variable of the case
GRIDS = {"precip": ("precip", "precipitation"),
         "pet": ("pet", "reference_evapotranspiration"),
         "temp": ("temperature", "air_temperature"), "swe": ("snowwater", "")}
SNOWFALL = datetime(2017, 1, 1, 5), datetime(2017, 1, 11, 5), \
    datetime(2017, 1, 21, 5)            # twice ten days with snow
WORDS = {"mm/h": "mm_h", "degC": "degC"}


@dataclass(frozen=True)
class Run:
    """A case, by its name."""

    data: dict                  # its configuration
    hours: int                  # of a step
    each: int                   # intervals of the weather in a step
    middle: datetime            # UTC, where the two halves meet


# ----------------------------- the cases -------------------------------
def camp_branch(work):
    """The two cases of Camp Branch, {name: Run}."""
    weather = work / "cold.nc"
    shutil.copy(work / t20.CASES[0] / "out" / "standard_case" / "forcing.nc",
                weather)
    with netCDF4.Dataset(weather, "a") as nc:
        nc["air_temperature"][:] -= 10
        names = {name: name for name in nc.variables if nc[
            name].dimensions == ("time", "y", "x")
            and name != "reference_evapotranspiration"}
    forcing = {"form": "grid", "path": str(weather), "elevation": "elevation",
               "utc_offset_hours": 0, "stamp": "start", "wind_height_m": 10,
               "variables": names}
    t20.write_rasters(work)
    write_melt_factors(work)
    example = yaml.safe_load("\n".join(
        line[4:] for line in template_text().splitlines()
        if line.startswith("  #     ") and line[8:].partition(":")[0]
        in NAMES))
    given = {"mfmin": {"path": str(work / "mfmin.tif"), "factor": 1},
             "mfmax": {"path": str(work / "mfmin.tif"), "factor": 2},
             "uadj": 0.15, "mbase": 0.5, "tipm": 0.5, "nmf": 0.6,
             "plwhc": 0.2, "scf": 1.2}
    found = {}
    for name, case, hours, snow, more in (
            ("cold", t20.CASES[0], 1, example, {}),
            # in 3 h the interflow of `given` would cross more than a cell
            ("cold_given", "given", 3, given, {"under": 0.001})):
        data = t20.configuration(work, work / f"snow_{name}", case,
                                 minutes=60 * hours)
        data["forcing"] = forcing
        settings = data["models"]["ef5"]
        settings |= {"snow": "snow17", "temperature_lapse_rate": LAPSE}
        settings["parameters"] |= {**snow, **more}
        found[name] = Run(data, hours, hours, datetime(2017, 2, 1, 5))
    return found


def write_melt_factors(work):
    """As t20.write_rasters(): forest and open land, 0.2 to 1 mm/degC."""
    row, col = np.mgrid[:60, :60]
    values = 0.6 + 0.4 * np.sin(row / 4) * np.cos(col / 5)
    with rasterio.open(
            work / "mfmin.tif", "w", driver="GTiff", dtype="float32", count=1,
            height=60, width=60, crs="EPSG:32617",
            transform=from_origin(265000, 3898000, 100, 100)) as dst:
        dst.write(values.astype("float32"), 1)


def chiwawa(work):
    """The two cases of Chiwawa. The settings are those of `end` in
    t18_end_to_end.py: the stamps of PNNL's tables are the end of an
    interval."""
    import t16_input_set as t16
    import t18_end_to_end as t18
    basin, found = t18.Chiwawa(), {}
    for engine in ("pyflwdir", "grass"):
        folder, data = t16.from_the_start(basin, engine, "snow")
        # both take the wind as it is, whatever its height
        data["forcing"] |= {"stamp": "end", "wind_height_m": 10}
        data["models"]["dhsvm"]["output"] = {"streamflow": "all"}
        data["models"]["ef5"] = {
            "snow": "snow17", "temperature_lapse_rate": LAPSE,
            "parameters": t20.DERIVED | CONIFERS, "start": "cold",
            "overland_manning_n": 0.1, "output": {"streamflow": "all"}}
        found[engine] = Run(data, 3, 1, datetime(1971, 4, 1, 8))
    return found


def build(work, name, run, part="", start=None, end=None, before=None):
    """Build a case, or a ``part`` of its period from the state of the run in
    ``before``; return the folder for EF5."""
    folder = work / f"snow_{name}{part}"
    data = {**run.data, "case": {**run.data["case"],
                                 "output_dir": str(folder / "out")},
            "period": {**run.data["period"], **{
                key: value for key, value in (("start", start), ("end", end))
                if value}}}
    settings = {**run.data["models"]["ef5"]}
    if before:
        settings["start"] = {"folder": str(before / "states")}
        settings["parameters"] = {
            key: value for key, value in settings["parameters"].items()
            if key != "iwu"}
    data["models"] = {"ef5": settings}
    return t20.build(folder, data)


# -------------------------- a year, criteria 1 to 6 --------------------
def year(ef5, work, name, run):
    """Build a case and run it; then once more with all that EF5 has in every
    step written out, for the second program."""
    folder = build(work, name, run)
    log = run_ef5(ef5, folder / "control.txt")
    new = t20.another(folder, work / f"snow_{name}_grids", "terrain",
                      "precip", "pet", "temp", "parameters")
    control = new / "control.txt"
    control.write_text(control.read_text().replace(
        "STYLE=SIMU", "STYLE=SIMU\nOUTPUT_GRIDS=" + "|".join([
            *(kind for kind, _ in GRIDS.values()), "precipaccum"])))
    run_ef5(ef5, control)
    # what EF5 writes out changes nothing
    for table in ("ts.outlet.crest.csv", "discharge.csv"):
        assert (folder / "output" / table).read_bytes() \
            == (new / "output" / table).read_bytes(), table
    case = Case(folder.parent / "standard_case")
    look = Look(case, run, new)
    row, balance = t20.compared(folder, log, case, look.water(), run.hours,
                                run.each)
    snow, more = look.results(t20.table(folder))
    shutil.rmtree(new)
    return {"case": name, **row}, {"case": name, **snow}, {
        "case": name, **more, **balance}


class Look:
    """The snow of a run of EF5 beside that of the second program."""

    def __init__(self, case, run, folder):
        self.case, self.run, self.folder = case, run, folder
        settings = run.data["models"]["ef5"]
        self.ends = case.ends(run.each)
        self.given = case.numbers(settings["parameters"], NAMES)
        self.snow, self.rounded = (
            Snow(case.maps["elevation"], run.hours, number=number,
                 **self.given) for number in (np.float64, np.float32))
        self.wanted = {
            "temp": case.temperature(settings["temperature_lapse_rate"],
                                     run.each),
            **{kind: case.rows(GRIDS[kind][1], run.each)
               for kind in ("precip", "pet")}}
        cells = len(case.row)
        self.off = {**dict.fromkeys(GRIDS, 0.0),
                    "swe": np.zeros(cells), "rounded": np.zeros(cells)}
        self.most, self.fell, self.flakes = np.zeros((3, cells))
        self.means = []

    def grid(self, kind, step):
        """What EF5 wrote out in a step, in the cells of the basin."""
        stamp = f"{self.ends[step].item():%Y%m%d_%H%M}"
        with rasterio.open(self.folder / "output"
                           / f"{kind}.{stamp}.crest.tif") as src:
            return src.read(1)[self.case.inside].astype("float64")

    def water(self):
        """What reaches the soil. The second program takes the weather from
        the grids of EF5, which are compared with the case besides: what is
        1 degC but for its last digit would be rain here and snow there."""
        rain, temperature = (Rows(*self.wanted[kind].shape, partial(
            self.grid, kind)) for kind in ("precip", "temp"))
        self.wanted = {kind: iter(rows)
                       for kind, rows in self.wanted.items()}
        return under_snow(rain, temperature, self.ends, self.snow,
                          self.after)

    def after(self, step, rain, temperature):
        """Compare the step that is over."""
        wanted = {kind: next(rows) for kind, rows in self.wanted.items()}
        for kind, found in (("precip", rain), ("temp", temperature),
                            ("pet", self.grid("pet", step))):
            self.off[kind] = max(self.off[kind], np.abs(
                found - wanted[kind]).max())
        self.rounded.step(rain, temperature, self.ends[step])
        found = self.grid("swe", step)
        for kind, pack in (("swe", self.snow), ("rounded", self.rounded)):
            own = pack.ice + pack.liquid
            self.off[kind] = np.maximum(self.off[kind], np.abs(found - own))
        own = self.snow.ice + self.snow.liquid
        self.most = np.maximum(self.most, own)
        falls = wanted["precip"] * self.run.hours
        flakes = np.where(temperature < 1, falls, 0)
        self.flakes += flakes
        self.fell += falls + flakes * (self.given["scf"] - 1)
        self.means.append((temperature.mean(), own.mean()))

    def results(self, table):
        """Two rows, for criteria 2 and 3 and for criterion 4."""
        inside, stamp = self.case.inside, f"{self.ends[-1].item():%Y%m%d_%H%M}"

        def left(name):
            with rasterio.open(self.folder / name) as src:
                return src.read(1)[inside].astype("float64")
        path, = (self.folder / "output").glob("qpeaccum.*.tif")
        water, ice, liquid = left(path), *(
            left(f"states/snow17_{kind}_{stamp}.tif") for kind in ("wi", "wq"))
        balance = 100 * ((water + ice + liquid + self.snow.lost) / self.fell
                         - 1)
        allowed = np.maximum(LIMITS["snow %"] / 100 * self.most,
                             LIMITS["snow mm"])
        beyond = self.off["swe"] > allowed
        temperature, swe = np.array(self.means).T
        count = {kind: len(list((self.folder / "output").glob(
            f"{kind}.*.crest.tif"))) for kind in GRIDS}
        return {
            **{f"{kind}_grids": number for kind, number in count.items()},
            "precip_off_mm_h": f"{self.off['precip']:.1e}",
            "pet_off_mm_h": f"{self.off['pet']:.1e}",
            "temp_off_degC": f"{self.off['temp']:.1e}",
            "swe_most_mm": round(float(self.most.max()), 1),
            "swe_most_mean_mm": round(float(swe.max()), 1),
            "swe_off_mm": round(float(self.off["swe"].max()), 4),
            "swe_off_of_the_limit": round(float(
                (self.off["swe"] / allowed).max()), 4),
            "swe_off_with_4_byte_numbers_mm": float(self.off["rounded"].max()),
            "cells_beyond_the_limit": int(beyond.sum()),
            "of_them_by_rounding": int(
                (beyond & (self.off["rounded"] == 0)).sum()),
            "table_temperature_off_degC": t20.largest(
                table.temperature - temperature, 4),
            "table_swe_off_mm": t20.largest(table.swe - swe, 4)}, {
            "fell_mm": round(float(self.fell.mean()), 2),
            "of_it_snow_mm": round(float((
                self.flakes * self.given["scf"]).mean()), 2),
            "reached_the_soil_mm": round(float(water.mean()), 2),
            "in_the_snow_at_the_end_mm": round(float((ice + liquid).mean()),
                                               2),
            "lost_when_ripe_mm": round(float(self.snow.lost.mean()), 3),
            "lost_when_ripe_most_mm": round(float(self.snow.lost.max()), 3),
            "snow_balance_off_pct": t20.largest(balance, 4)}


# --------------------------- criteria 8 and 9 --------------------------
def halves(ef5, work, name, run):
    """A run in two parts, the second from the state of the first; and the
    water in the snow between them, mm."""
    flows, before = [], None
    for part, limits in (("_first_half", {"end": run.middle}),
                         ("_second_half", {"start": run.middle})):
        before = build(work, name, run, part, before=before, **limits)
        run_ef5(ef5, before / "control.txt")
        flows.append(t20.discharge(before))
        if part == "_first_half":
            between = float(t20.table(before).swe.iloc[-1])
    return pd.concat(flows), between


# ----------------------------- an hour of frost ------------------------
def hour_of_frost(ef5, work, minutes):
    """The weather of t20.hour_of_rain(), but 8 degC, and -5 degC in the step
    that holds the hour from 13 to 14 h of July 4 on the clock of the file."""
    hours = minutes // 60
    first = {1: 13, 3: 12}[hours]       # local, where that step begins
    data, folder = t20.station_case(
        work, f"frost_{minutes}", minutes,
        lambda end: -5 if datetime(2017, 7, 4, first) < end <= datetime(
            2017, 7, 4, first + hours) else 8)
    settings = data["models"]["ef5"]
    settings |= {"snow": "snow17", "temperature_lapse_rate": LAPSE}
    settings["parameters"] |= CONIFERS
    found = t20.build(folder, data)
    run_ef5(ef5, found / "control.txt")
    table = t20.table(found)
    snowy = table[table.swe > 0]
    step = timedelta(minutes=minutes)
    return {"step_h": hours, "precipitation_mm": 7.2,
            "from_utc": "2017-07-04 18:00", "to_utc": "2017-07-04 19:00",
            "first_step_with_snow_from":
                f"{snowy.index[0] - step:%Y-%m-%d %H:%M}",
            "to": f"{snowy.index[0]:%Y-%m-%d %H:%M}",
            "snow_mm_after_it": round(float(snowy.swe.iloc[0]), 2),
            "water_to_the_soil_before_mm": round(float(
                table.precipitation[:snowy.index[0]].sum()) * hours, 2)}


# ------------------------------- mistakes ------------------------------
SNOWY = "temp/temp_2017011618.tif"
STATE = "states/snow17_wi_20170111_0500.tif"
ONE = t20.ONE
MISTAKES = {
    "one file of the temperature missing": lambda f: (f / SNOWY).unlink(),
    ONE + "in one grid of the temperature": lambda f: t20.change(
        f / SNOWY, t20.without()),
    "temperature over half of the basin": t20.every("temp", t20.without(38)),
    "temperature in kelvin": t20.every("temp", lambda v: np.where(
        v == -9999, v, v + 273.15)),
    "the heights of the temperature missing": lambda f: (
        f / "terrain" / "dem.tif").unlink(),
    "the ice of the state missing": lambda f: (f / STATE).unlink(),
    ONE + "in the ice of the state": lambda f: t20.change(
        f / STATE, t20.without(nodata=-9))}


def some_days(ef5, work, run):
    """Ten days with snow from the state of ten days before."""
    begin, middle, end = SNOWFALL
    before = build(work, "days", run, "_before", begin, middle)
    run_ef5(ef5, before / "control.txt")
    good = build(work, "days", run, "", middle, end, before)
    shutil.copytree(good / "states", good.parent / "states")
    run_ef5(ef5, good / "control.txt")
    return good


def mistake(ef5, work, name):
    good = work / "snow_days" / "out" / "ef5"
    row = t20.mistake(ef5, work, name, good, MISTAKES[name],
                      good.parent / "states")
    folder = work / "mistakes" / name.replace(" ", "_")
    wrong, right = (t20.table(f) for f in (folder, good))
    same = len(wrong) == len(right)
    return row | ({"swe_at_the_end_mm": float(wrong.swe.iloc[-1]),
                   "swe_right_mm": float(right.swe.iloc[-1])} if same else {})


# -------------------------------- all ----------------------------------
def problems_of(rows, snows, balances, frosts, wrong):
    """What is not within the limits."""
    found, limits = [], t20.LIMITS

    def need(what, good):
        if not good:
            found.append(what)
    for row in rows:
        name = row["case"]
        need(f"1, {name}: EF5 did not run every step", (
            row["missingQPE"] == 0 and row["rows"] == row["steps"]
            and row["rows_at_the_end_of_a_step"]
            and row["walked"] == "{0} of {0}".format(row["basin_cells"])))
        need(f"5, {name}: the soil water",
             row["soil_water_off_pct"] <= limits["soil water %"])
        need(f"5, {name}: the flow", max(
            row["fast_flow_off"], row["slow_flow_off"])
            <= limits["flow 0.001 mm/s"])
        need(f"5, {name}: the interflow",
             row["interflow_off_pct"] <= limits["interflow %"])
        need(f"6, {name}: the channel cells",
             row["channel_cells_are_the_network"])
        need(f"8, {name}: two halves are not the whole",
             row["two_halves_as_printed"]
             and row["snow_between_the_halves_mm"] > 10)
        need(f"9, {name}: a second build differs: {row['files_that_differ']}",
             row["files_that_differ"] == 0)
    for row, snow in zip(rows, snows):
        name = row["case"]
        need(f"2, {name}: the grids", all(
            snow[f"{kind}_grids"] == row["steps"] for kind in GRIDS)
            and all(float(snow[f"{kind}_off_{WORDS[unit]}"])
                    <= LIMITS[f"grid {unit}"] for kind, unit in (
                        ("precip", "mm/h"), ("pet", "mm/h"),
                        ("temp", "degC"))))
        need(f"3, {name}: the snow", snow["cells_beyond_the_limit"]
             == snow["of_them_by_rounding"])
    for row in balances:
        need(f"4, {row['case']}: the balance of the snow",
             row["snow_balance_off_pct"] <= LIMITS["snow balance %"])
        need(f"5, {row['case']}: the balance",
             row["balance_off_pct"] <= limits["balance %"])
    for row in frosts:
        need(f"10, steps of {row['step_h']} h: the hour of frost", (
            row["first_step_with_snow_from"] <= row["from_utc"]
            and row["to_utc"] <= row["to"]
            and row["snow_mm_after_it"] == row["precipitation_mm"]
            and row["water_to_the_soil_before_mm"] == 0))
    for row in wrong:
        need(f"7, {row['mistake']}", row["the_check"]
             and row["ef5_not_started"])
    return found


def main():
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("ef5", type=Path)
    parser.add_argument("work", type=Path)
    parser.add_argument("basins", nargs="*", metavar="BASIN",
                        help="camp_branch or chiwawa; both without it")
    parser.add_argument("--write", type=Path, metavar="FOLDER")
    args = parser.parse_args()
    ef5, work = args.ef5.resolve(), args.work.resolve()
    known = {"camp_branch": camp_branch, "chiwawa": chiwawa}
    if set(args.basins) - set(known):
        parser.error("BASIN is camp_branch or chiwawa")
    os.environ["OMP_NUM_THREADS"] = "1"     # several run at a time
    runs = {}
    for basin in args.basins or known:
        runs |= known[basin](work)
    frosts = wrong = ()
    with ProcessPoolExecutor(4) as pool:
        years = [pool.submit(year, ef5, work, *item) for item in runs.items()]
        parts = [pool.submit(halves, ef5, work, *item)
                 for item in runs.items()]
        others = [pool.submit(build, work, *item, "_again")
                  for item in runs.items()]
        if "cold" in runs:
            frosts = pool.map(partial(hour_of_frost, ef5, work), (60, 180))
            pool.submit(some_days, ef5, work, runs["cold"]).result()
            wrong = pool.map(partial(mistake, ef5, work), MISTAKES)
        rows, snows, balances = zip(*(item.result() for item in years))
        for row, part, other in zip(rows, parts, others):
            name = row["case"]
            flow, between = part.result()
            row |= {"two_halves_as_printed": bool(flow.equals(t20.discharge(
                        work / f"snow_{name}" / "out" / "ef5"))),
                    "snow_between_the_halves_mm": round(between, 1)}
            differ, count = t20.files_that_differ(
                work / f"snow_{name}" / "out", other.result().parent)
            row |= {"files": count,
                    "files_that_differ": "; ".join(differ) or 0}
        frosts, wrong = list(frosts), list(wrong)
    for name, found in (("snow_cases", rows), ("snow", snows),
                        ("snow_balance", balances),
                        ("hour_of_frost", frosts), ("snow_mistakes", wrong)):
        if found:
            t20.write(args.write, name, found)
    failed = problems_of(rows, snows, balances, frosts, wrong)
    print("\n".join(["", *failed]) if failed else "\nall criteria are met")
    raise SystemExit(bool(failed))


if __name__ == "__main__":
    main()
