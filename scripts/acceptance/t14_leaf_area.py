"""The measured season of the leaves in whole cases (T14, issue #80).

    export CB_MET=/path/to/met_file.txt       # as for t09_camp_branch_flows.py
    export CB_DHSVM=/path/to/DHSVM
    export CB_GDAL_PYTHON=/usr/bin/python3
    export CB_WORK=~/camp_branch
    export CHI_WORK=~/chiwawa_ef5             # as for t11_chiwawa_flows.py
    python scripts/acceptance/t14_leaf_area.py [PART ...] [--write FOLDER]
    python scripts/acceptance/t14_leaf_area.py --nlcd FOLDER
        --end-to-end FOLDER [--write FOLDER]

measured_leaf_area.py computes the season, and t14_nlcd.py and
t18_end_to_end.py say what flow the table gives with it. This script has what
they do not show, in four parts: files, winter, public_winter and weather. It
takes all of them, or those that are named. All need the network.

`files`: what a case with its own vegetation has from the change, which should
be nothing. The package as it was at BEFORE, taken out of git, and the package
as it is build the same configurations with pyflwdir:

- `values` of t18_end_to_end.py for Camp Branch and Chiwawa: soil, vegetation
  and constants of the present input. Every file has to be the same, byte for
  byte, but for the time of writing in two of them.
- `tables` of the same script for Camp Branch, with the tables of the package
  and for EF5 as well. Every file of the input of EF5 has to be the same: it
  has no canopy. Which others are not is given.

`winter`: the leaf area that serves best in a month without leaves. DHSVM has
one number for the rain that a canopy holds back, which its wood does too, and
for what it transpires, which it does not. (The light that passes the trees
follows from their height in this case, not from the leaf area.) The reference
is a canopy of WOOD, as the wood of the sites has it, that cannot open its
stomata. From the same state it runs from November to March, and so do
canopies that have some leaf area and nothing else changed. Reported, without
a limit: by how much their evapotranspiration is off that of the reference,
and the leaf area at which it would be the same. On Camp Branch with the land
cover of 2015, in two winters; with the rain that a unit of leaf area holds in
the case and by default in the package; and with the understory of the table
and one of 0.1. That is about what photographs taken downwards have in November
and March, at nine of the 14 sites; from the months between there are next to
none (`PAI_down` of the same data).

`public_winter`: the same test without the station file of Camp Branch, in the
winter of 2016 to 2017 of the case with the weather of AORC (below), from the
state a month after a cold start. The variables of the present case have to be
set, and it is not read. The test is made for both ways in which DHSVM takes
the light that passes the trees: from their height, the default, and from
their leaf area (`variable_light_transmittance: false`), where a canopy that
has more of one lets less light through.

`weather`: what the record of AORC (aorc_2026_12_27.md) and that of the M2
report (m2_report_2026_12_28.md) say that its terrain, its humidity in frost
and the height of its wind are worth in DHSVM. Their cases have the vegetation
of this table. The same runs of the water year 2017 with the table as it is,
and for Camp Branch with the package at BEFORE too, which has to give the
numbers of the records. The mass error stays below 1 mm; the rest is reported,
without a limit.

`--nlcd` and `--end-to-end` take what the two other scripts wrote with their
own --write, for Chiwawa and Camp Branch, and compare it with their records
(nlcd_2026_12_27.md, end_to_end_2026_12_28.md) row by row. Only the rows of
runs that have this table of classes may differ, and those are written. The
mass error of these stays below 1 mm, which is less than 0.1% of what falls
on either basin in a year, and the flow of the year at the outlet of Chiwawa
within 0.5% of that with the table before. With --nlcd the flow of Chiwawa by
day and by month is written too, as m2_report_2026_12_28 has it for figure 1
of the M2 report; it is read from the runs in CHI_WORK.

On 4 cores and beside other runs `files` took 5 minutes, `winter` 8,
`public_winter` 4, and `weather` an hour, most of it for Chiwawa, whose 865
stations DHSVM reads in every step. Of Camp Branch, whose station file is not
in this repository, `files` and `winter` have no number but these differences.

Exit status 1 if a criterion fails; the script stops if a build or a run does
not end well.
"""

import argparse
import os
import re
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

for needed in ("CB_MET", "CB_DHSVM", "CB_GDAL_PYTHON", "CB_WORK"):
    if needed not in os.environ:
        raise SystemExit(f"set {needed}; see the head of this file")

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import yaml  # noqa: E402

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import m2_report  # noqa: E402
import t12_soil as t12  # noqa: E402
import t12_solus100 as solus  # noqa: E402
import t14_vegetation as t14  # noqa: E402
import t15_aorc as aorc  # noqa: E402
import t16_input_set as t16  # noqa: E402
import t18_end_to_end as t18  # noqa: E402
import t20_ef5 as t20  # noqa: E402

from forktail import nlcd  # noqa: E402
from forktail.standard_case import read_case  # noqa: E402

ROOT = HERE.parents[1]
AUDIT = ROOT / "docs" / "audit"
BEFORE = "52c2a94"              # the last merge with the season of Noah-MP
# What has another name since then: the package, two keys, and for these keys
# the format of a case
RENAMED = (("written by casewright", "written by Forktail"),
           ("casewright", "forktail"), ("licence", "license"),
           ("vapour", "vapor"), ("FORMAT_VERSION = 1", "FORMAT_VERSION = 2"))
PARTS = "files", "winter", "public_winter", "weather"
TASK = "t14_leaf_area"
LEAFLESS = 11, 12, 1, 2, 3
WINTERS = 2016, 2017            # the years in which they begin
TRIED = 0.1, 0.4, 0.7, 1.0, 2.0
WOOD = 1.0
UNDERSTORY = {"of the table, 3.0": 3.0, "as measured, 0.1": 0.1}
HELD = {"of the case": "0.0004", "of the package": "0.0001"}     # m
LIGHT = {"height": True, "leaf_area": False}    # by which it passes the trees
# The runs of the two records beside the case, by the names of their folders.
RECORDS = {
    "own_terrain": ("aorc_2026_12_27/own_terrain.csv", "AORC's terrain"),
    "over_ice": ("aorc_2026_12_27/over_ice.csv", "humidity over ice"),
    "wind_at_reference": ("m2_report_2026_12_28/wind.csv", "wind at 36 m")}
REDONE = {"nlcd": "nlcd_2026_12_27", "end_to_end": "end_to_end_2026_12_28"}
# Not compared: wader had fewer rules when this table was made.
NOT_COMPARED = {("nlcd_2026_12_27", "wader.csv")}
COMPARED = ("largest_snow_pct", "flow_all_pct", "flow_nov_mar_pct",
            "flow_highest_1pct_steps_pct", "flow_nse_daily",
            "flow_of_their_middle_80pct")
MASS_ERROR = 1.0                # mm
YEAR_OF_CHIWAWA = 0.5           # %


class Chiwawa(t18.Chiwawa):
    task = TASK


class CampBranch(t18.CampBranch):
    task = TASK


class PresentCase(t14.CampBranch):
    """The present input of Camp Branch, for another vegetation in it."""
    task = TASK
    land_cover = t18.CampBranch.land_cover


def the_package_before(folder):
    """The environment in which Python takes the package as it was. It gets
    the names of now: so the same command starts it, it reads the same
    configuration, it writes the same first line into its files, and its cases
    can be read."""
    packed = subprocess.run(["git", "archive", BEFORE, "src"], cwd=ROOT,
                            check=True, capture_output=True).stdout
    subprocess.run(["tar", "-x", "-C", t16.empty(folder)], input=packed,
                   check=True)
    package = folder / "src" / "casewright"
    for path in (*package.rglob("*.py"), *package.rglob("*.yaml")):
        text = path.read_text(encoding="utf-8")
        for then, now in RENAMED:
            text = text.replace(then, now)
        path.write_text(text, encoding="utf-8")
    package.rename(package.with_name("forktail"))
    environment = {"PYTHONPATH": str(folder / "src")}
    used = subprocess.run(
        [sys.executable, "-c", "import forktail; print(forktail.__file__)"
         ], env={**os.environ, **environment}, check=True,
        capture_output=True, text=True).stdout
    if not used.startswith(str(folder)):
        raise SystemExit(f"Python takes {used.strip()} for the package at "
                         f"{BEFORE}")
    return environment


def built(folder, data, name, environment=()):
    """Build a configuration and leave what is made in ``folder / name``."""
    path = folder / "case.yaml"
    path.write_text(yaml.safe_dump(data))
    status, said = solus.build(path, environment)
    if status:
        raise SystemExit(f"{path}: forktail build failed\n{said}")
    made = folder / name
    made.parent.mkdir(exist_ok=True)
    return Path(data["case"]["output_dir"]).rename(made)


# ------------------------------ the files ------------------------------
def file_rows(basin, what, before):
    """How many files in each part of a case differ from those that the
    earlier package makes."""
    folder, data = t18.configuration(basin, "pyflwdir", what)
    if what == "tables":        # for EF5 too, as in t20_against_dhsvm.py
        data["forcing"]["wind_height_m"] = 10
        data["models"]["ef5"] = {
            "snow": "none", "parameters": dict(t20.DERIVED),
            "start": "cold", "overland_manning_n": 0.1}
    found = {}
    for row in solus.compared(basin, built(folder, data, "before", before),
                              built(folder, data, "now")):
        found.setdefault(Path(row["file"]).parts[0], []).append(row)
    return [{"basin": basin.name, "case": what, "part": part,
             "files": len(rows),
             "not_the_same": sum(row["same"] != "yes" for row in rows),
             "which": " ".join(row["file"].removeprefix(f"{part}/") for row
                               in rows if row["same"] != "yes")}
            for part, rows in sorted(found.items())]


# ------------------------------ the winter -----------------------------
def with_entries(text, section, entries):
    for key, value in entries.items():
        text = t12.set_entry(text, section, key, value)
    return text


def canopy(text, number, area, under, shut=False):
    """The INPUT file with this leaf area over and under the class in the
    months without leaves."""
    given = t12.entries(text, "VEGETATION")
    changed = {}
    for layer, value in (("Overstory", area), ("Understory", under)):
        months = given[f"{layer} Monthly LAI {number}"].split()
        for month in LEAFLESS:
            months[month - 1] = f"{value:g}"
        changed[f"{layer} Monthly LAI {number}"] = " ".join(months)
    if shut:                    # the overstory is the first of the numbers
        for key, value in (("Minimum Resistance", "1e6"),
                           ("Maximum Resistance", "1e7")):
            changed[f"{key} {number}"] = " ".join(
                [value, *given[f"{key} {number}"].split()[1:]])
    return with_entries(text, "VEGETATION", changed)


def against_the_wood(total):
    """How far the evapotranspiration of each canopy in TRIED is off that of
    one that has only its wood, in %, and the leaf area at which it would be
    the same, where there is one. ``total`` gives it for a leaf area and for
    stomata that are shut or not."""
    off = [100 * (total(area, False) / total(WOOD, True) - 1)
           for area in TRIED]
    return {**{f"with_{area}_pct": round(value, 1)
               for area, value in zip(TRIED, off)},
            "the_same_at": round(float(np.interp(0, off, TRIED)), 2)
            if off[0] < 0 and off == sorted(off) else "none"}


def winter_rows(basin):
    case, said = t14.build(basin, "winter", {
        "map": "nlcd", "year": basin.land_cover}, basin.folder / "cache")
    print("\n".join(said))
    text = t14.with_vegetation(basin.text, case,
                               basin.folder / "winter" / "veg.bin")
    names = [item.name for item in case.vegetation.classes]
    number = names.index("deciduous_forest") + 1
    inside = case.fields["vegetation_class"].values[basin.mask]
    share = round(100 * float((inside == number).mean()), 1)

    def whole(how):
        """From the state of the case to the second winter, with the state at
        the start of both."""
        name = f"winter_{how.split()[-1]}"
        basin.run(name, with_entries(with_entries(with_entries(
            text, "CONSTANTS", {"Rain LAI Multiplier": HELD[how]}),
            "TIME", {"Model End": f"11/02/{WINTERS[-1]}-00"}), "OUTPUT", {
                "Number of Model States": len(WINTERS), **{
                    f"State Date {i}": f"11/01/{year}-00"
                    for i, year in enumerate(WINTERS, start=1)}}))
        return basin.folder_of(name) / "output"

    def evapotranspiration(job):
        how, states, year, under, area, shut = job
        name = "winter_" + "_".join(map(str, (
            how.split()[-1], year, under, area, "shut" if shut else "open")))
        state = t16.empty(basin.folder / name)
        for path in states.glob(f"*.State.11.01.{year}*"):
            shutil.copy(path, state)
        given = with_entries(with_entries(text, "CONSTANTS", {
            "Rain LAI Multiplier": HELD[how]}), "TIME", {
                "Model Start": f"11/01/{year}-00",
                "Model End": f"04/01/{year + 1}-00"})
        given = re.sub(r"(?m)^State Date.*\n", "", with_entries(
            given, "OUTPUT", {"Initial State Directory": f"{state}/",
                              "Number of Model States": 0}))
        basin.run(name, canopy(given, number, area, under, shut))
        return aorc.aggregated(basin.folder_of(name), "TotalET").sum()

    with ThreadPoolExecutor(4) as pool:
        states = dict(zip(HELD, pool.map(whole, HELD)))
        jobs = [(how, states[how], year, under, area, shut)
                for how in HELD for year in WINTERS
                for under in UNDERSTORY.values()
                for area, shut in ((WOOD, True), *((area, False)
                                                   for area in TRIED))]
        found = dict(zip(((job[0], *job[2:]) for job in jobs),
                         pool.map(evapotranspiration, jobs)))
    rows = []
    for how in HELD:
        for name, under in UNDERSTORY.items():
            for year in WINTERS:
                rows.append({
                    "basin": basin.name, "deciduous_forest_pct": share,
                    "rain_on_a_unit_of_leaf_area": f"{how}, {HELD[how]} m",
                    "understory": name, "winter": f"{year} to {year + 1}",
                    **against_the_wood(lambda area, shut: found[
                        how, year, under, area, shut])})
    return rows


def public_winter_rows():
    """The same for the case with the weather of AORC, a month after its cold
    start, with the light by the height of the trees and by their leaves."""
    basin = {one.name: one for one in aorc.BASINS}["camp_branch"]
    folder = t16.empty(Path(basin.folder).with_name(TASK) / "public_winter")
    data, cases = basin.configuration(folder), {}
    data["case"]["cache_dir"] = str(folder / "cache")
    for light, by_height in LIGHT.items():
        data["models"]["dhsvm"]["variable_light_transmittance"] = by_height
        cases[light] = built(folder, data, light) / "dhsvm"
    case = read_case(folder / "height" / "standard_case")
    number = [item.name for item in case.vegetation.classes].index(
        "deciduous_forest") + 1
    inside = case.fields["vegetation_class"].values[
        case.fields["basin_mask"].values == 1]
    share = round(100 * float((inside == number).mean()), 1)
    year = basin.year[0].astype(object).year
    begin = f"11/01/{year}-00:00"

    def run(light, name, parts, text):
        made = aorc.again(cases[light], name, "input", "forcing", *parts)
        for path in () if parts else (cases[light].with_name(
                "begun") / "output").glob(f"*.State.11.01.{year}*"):
            (made / "state").mkdir(exist_ok=True)
            shutil.copy(path, made / "state")
        (made / "INPUT").write_text(text)
        return t16.finished(made)

    def month(light):
        """From the cold start to the state of the first of November."""
        text = with_entries((cases[light] / "INPUT").read_text(), "TIME", {
            "Model End": begin})
        run(light, "begun", ["state"], with_entries(text, "OUTPUT", {
            "State Date 1": begin}))

    def evapotranspiration(job):
        light, held, under, area, shut = job
        text = with_entries((cases[light] / "INPUT").read_text(),
                            "CONSTANTS", {"Rain LAI Multiplier": held})
        text = with_entries(text, "TIME", {
            "Model Start": begin, "Model End": f"04/01/{year + 1}-00:00"})
        text = re.sub(r"(?m)^State Date.*\n", "", with_entries(
            text, "OUTPUT", {"Number of Model States": 0}))
        made = run(light, "_".join(map(str, (
            held, under, area, "shut" if shut else "open"))), [],
            canopy(text, number, area, under, shut))
        return 1000 * aorc.aggregated(made, "TotalET").sum()

    with ThreadPoolExecutor(4) as pool:
        list(pool.map(month, LIGHT))
        jobs = [(light, held, under, area, shut) for light in LIGHT
                for held in HELD.values() for under in UNDERSTORY.values()
                for area, shut in ((WOOD, True), *((area, False)
                                                   for area in TRIED))]
        found = dict(zip(jobs, pool.map(evapotranspiration, jobs)))
    return [{
        "basin": basin.name, "deciduous_forest_pct": share,
        "light_by": light, "rain_on_a_unit_of_leaf_area": f"{held} m",
        "understory": name, "winter": f"{year} to {year + 1}",
        "with_the_wood_mm": round(found[light, held, under, WOOD, True], 1),
        **against_the_wood(lambda area, shut: found[
            light, held, under, area, shut])}
            for light in LIGHT for held in HELD.values()
            for name, under in UNDERSTORY.items()]


# ------------------------------ the weather ----------------------------
def weather_jobs(basin, before, pool):
    """Build the water year of a basin and begin its runs. Returns {when:
    {what: (the basin with the folder of these runs, a promise)}}."""
    folder = t16.empty(Path(basin.folder).with_name(TASK) / "weather"
                       / basin.name)
    here = SimpleNamespace(name=basin.name, minutes=basin.minutes,
                           folder=folder)
    data = basin.configuration(folder)
    data["case"]["cache_dir"] = str(folder / "cache")
    packages = {"now": {}}
    if basin.name == "camp_branch":
        packages = {"before": before, **packages}
    runs = {}
    for when, environment in packages.items():
        first = built(folder, data, f"{when}/first", environment)
        if when == next(iter(packages)):    # the terrain is that of AORC
            with patch.dict(aorc.YEARS, {year: aorc.SEASONS for year
                                         in (aorc.BEFORE, "2017")},
                            clear=True):
                _, moved = aorc.terrain_rows(
                    here, read_case(first / "standard_case"),
                    aorc.Reader(folder / "gdal"), [])
        run = first / "dhsvm"
        place = SimpleNamespace(name=basin.name, minutes=basin.minutes,
                                folder=folder / when)
        runs[when] = place, {
            "the case": pool.submit(t16.finished, run),
            "own_terrain": pool.submit(
                t16.finished, aorc.on_its_own_terrain(run, moved)),
            "over_ice": pool.submit(t16.finished, aorc.over_ice(run)),
            "wind_at_reference": pool.submit(m2_report.wind_row, place)}
    return runs


def weather_rows(before):
    """The numbers of the records, made again, and what the table itself does
    to the case where it was built with both."""
    def row_of(basin, when, what, folder, found, record):
        return {"basin": basin, "what": what, "table": when,
                "mass_error_mm": t18.balance(folder)["mass_error_mm"],
                **{key: str(found[key]) if found else "" for key in COMPARED},
                **{f"{key}_of_the_record": "" if record is None
                   else record[key] for key in COMPARED}}

    rows = []
    with ThreadPoolExecutor(4) as pool:
        started = {basin.name: weather_jobs(basin, before, pool)
                   for basin in aorc.BASINS}
        for name, packages in started.items():
            earlier = None
            for when, (place, jobs) in packages.items():
                case = jobs["the case"].result()
                rows.append(row_of(name, when, "the case", case, earlier
                                   and aorc.worth(place, earlier, case), None))
                earlier = case
                for what, (path, words) in RECORDS.items():
                    done = jobs[what].result()
                    if isinstance(done, Path):
                        done = aorc.worth(place, case, done)
                    rows.append(row_of(
                        name, when, words, case.with_name(what), done,
                        pd.read_csv(AUDIT / path, dtype=str).set_index(
                            "basin").loc[name]))
    return rows


# ------------------------------ the records ----------------------------
def has_the_table(row):
    """Whether a row of a record is of a run with this table of classes, or
    of one of the numbers that were to change in it."""
    if "soil_layers_m" in row:
        return (row["class"] in nlcd.SEASON
                and row["canopy_layer"] == "overstory"
                and row["value"] in ("lai", "albedo"))
    return any(re.fullmatch(r"nlcd_\d{4}.*|every_class|\w+_tables", str(cell))
               for cell in row.values())


def against_the_record(folder, record):
    """The rows of the tables in a folder that are not those of a record,
    {table: rows}, and what is wrong with them. Arrowwood is left out. A table
    of the record that the folder does not have is that of another script, and
    has to be without a run with this table of classes."""
    changed, wrong = {}, []
    for path in sorted((AUDIT / record).glob("*.csv")):
        if (record, path.name) in NOT_COMPARED:
            continue
        old, new = ([row for row in pd.read_csv(
            place, dtype=str, keep_default_na=False).to_dict("records")
            if row.get("basin") != "arrowwood"] if place.exists() else None
            for place in (path, folder / path.name))
        if new is None:
            print(f"{folder} has no {path.name}")
            if any(map(has_the_table, old)):
                wrong.append(f"{path.name} of {record} is not in {folder}")
            continue
        if len(old) != len(new):
            wrong.append(f"{path.name}: {len(new)} rows, and {len(old)} in "
                         f"{record}")
            continue
        rows = [pair for pair in zip(old, new) if pair[0] != pair[1]]
        wrong += [f"{path.name}: {now} is not as in {record}"
                  for _, now in rows if not has_the_table(now)]
        wrong += [f"{path.name}: {now['mass_error_mm']} mm in {now}"
                  for _, now in rows if "mass_error_mm" in now
                  and not abs(float(now["mass_error_mm"])) < MASS_ERROR]
        if path.name == "flow_change.csv":
            for before, now in rows:
                year = [1 + float(row["all_pct"]) / 100
                        for row in (before, now)]
                if (now["basin"], now["point"]) == ("chiwawa", "outlet") \
                        and abs(year[1] / year[0] - 1) > (
                            YEAR_OF_CHIWAWA / 100):
                    wrong.append(f"{path.name}: {now['all_pct']}% in {now}, "
                                 f"and {before['all_pct']}% in {record}")
        if rows:
            changed[path.stem] = [now for _, now in rows]
    return changed, wrong


def figure_rows():
    """The flow at the outlet of Chiwawa with the present vegetation and with
    the map of 2025, by month and by day."""
    new, old, *_ = m2_report.PANELS["vegetation"]
    package, present = (flow[flow.index < m2_report.END] for flow in map(
        m2_report.outlet, (new, old)))
    days = pd.DataFrame({"present_m3_s": present, "package_m3_s": package}
                        ).resample("D").mean().round(3)
    record = pd.read_csv(AUDIT / "m2_report_2026_12_28" / "flow_by_day.csv")
    wrong = [] if np.array_equal(
        days["present_m3_s"], record["vegetation_present_m3_s"]) else [
            "the flow of Chiwawa with the present vegetation is not as in "
            "m2_report_2026_12_28"]
    days.insert(0, "date", days.index.strftime("%Y-%m-%d"))
    return {"chiwawa_2025_by_month": m2_report.month_rows(
        "vegetation", package, present),
        "chiwawa_2025_by_day": days.to_dict("records")}, wrong


# ------------------------------ the script -----------------------------
def failures(tables):
    failed = [f"{row['basin']}, {row['case']}, {row['part']}: "
              f"{row['not_the_same']} of {row['files']} files are not as "
              f"before: {row['which']}" for row in tables.get("files", ())
              if row["not_the_same"] and (row["case"] == "values"
                                          or row["part"] == "ef5")]
    failed += [f"{row['basin']}, {row['what']}: {key} is {row[key]} with the "
               f"table before, and {row[f'{key}_of_the_record']} in the "
               "record" for row in tables.get("weather", ())
               if row["table"] == "before" for key in COMPARED
               if row[key] != row[f"{key}_of_the_record"]]
    failed += [f"{row['basin']}, {row['what']}: {row['mass_error_mm']} mm"
               for row in tables.get("weather", ())
               if not abs(row["mass_error_mm"]) < MASS_ERROR]
    return failed


def main():
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("parts", nargs="*", metavar="PART",
                        help=", ".join(PARTS))
    for name in ("--nlcd", "--end-to-end"):
        parser.add_argument(name, type=Path, metavar="FOLDER")
    parser.add_argument("--write", type=Path, metavar="FOLDER")
    args = parser.parse_args()
    unknown = set(args.parts) - set(PARTS)
    if unknown:
        parser.error(f"no such part: {', '.join(sorted(unknown))}")
    given = {name: folder for name, folder in (
        ("nlcd", args.nlcd), ("end_to_end", args.end_to_end)) if folder}
    parts = args.parts or (() if given else PARTS)

    sys.stdout.reconfigure(line_buffering=True)
    tables, failed = {}, []
    for name, folder in given.items():
        changed, wrong = against_the_record(folder, REDONE[name])
        tables |= {f"{name}_{table}": rows for table, rows in changed.items()}
        if name == "nlcd":
            rows, more = figure_rows()
            tables |= rows
            wrong += more
        failed += wrong
    if {"files", "weather"} & set(parts):
        before = the_package_before(Path(
            os.environ["CB_WORK"]).expanduser().resolve() / TASK / BEFORE)
    if "files" in parts:
        basin = CampBranch()
        tables["files"] = [row for case in (
            (Chiwawa(), "values"), (basin, "values"), (basin, "tables"))
            for row in file_rows(*case, before)]
    if "winter" in parts:
        tables["winter"] = winter_rows(PresentCase())
    if "public_winter" in parts:
        tables["public_winter"] = public_winter_rows()
    if "weather" in parts:
        tables["weather"] = weather_rows(before)
    for name, rows in tables.items():
        print(f"\n{name}\n" + pd.DataFrame(rows).to_string(index=False))
        if args.write:
            args.write.mkdir(parents=True, exist_ok=True)
            t12.write(args.write / f"{name}.csv", rows)
    failed += failures(tables)
    print("\n" + ("\n".join(failed) or "all criteria are met"))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
