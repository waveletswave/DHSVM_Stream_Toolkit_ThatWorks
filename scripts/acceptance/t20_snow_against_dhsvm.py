"""EF5 beside DHSVM where snow lies for months: Chiwawa (T20).

    export CB_MET=/path/to/met_file.txt       # as for t18_end_to_end.py; the
    export CB_DHSVM=/path/to/DHSVM            # file of CB_MET is not read
    export CB_GDAL_PYTHON=/usr/bin/python3
    export CB_WORK=~/camp_branch
    export CHI_WORK=~/chiwawa_ef5
    python scripts/acceptance/t20_snow_against_dhsvm.py EF5 WORK
                                                        [--write FOLDER]

One configuration names both models, that of `pyflwdir` and `grass` in
t20_snow.py: the weather of 13 places, the soil and the forest of PNNL's case,
the derived parameters for EF5, and for its snow what the National Weather
Service gives for conifers. Each model runs through the year twice from a cold
start, the second time from its own state at the end of the first, and the
second runs are compared: the flow at the outlet and at the three reaches of
T18, without the first five days, and the water in the snow at the end of every
month. The snow of EF5 here is that of crest_again.py, which has EF5's in every
cell (t20_snow.py) and is held against the mean that EF5 writes out.

EF5's snow is not Snow-17 as published, and the store of its interflow has no
upper limit. More runs of EF5 alone, with the network of pyflwdir, say what
that is worth:

- `published`: EF5 without its snow model gets the rain and the melt that the
  second program makes with none of the three faults (FAULTS there).
- `one_factor`: what a user can do. mfmin and mfmax are both the mean that the
  melt factor as published has from April to June, and nmf is the one of the
  table times 6 h through the step.
- `at_once`: with EF5's snow, but all interflow is in a channel at the end of
  the step in which it forms.
- `published_at_once`: both.

`at_once` takes two things away, how slow the interflow is and that its store
has no upper limit. EF5 has no such limit to switch on. The second program can
have one, so that has the two years again, with one thing changed at a time
(CAUSES): a cell holds no more than its soil has room for and the rest is in a
channel; the interflow is ten times as fast and no cell has a limit; the melt
factors are the highest that the table has for dense conifers; the
evapotranspiration is as small as DHSVM's. It leaves out the way through the
channels, which takes hours, and the runs that EF5 has too show how close it
is.

There is no limit. The parameters of EF5 are those of tables and equations and
calibrated for no basin, DHSVM has a canopy that holds snow and an energy
balance, and nothing says that it is right.

snow_against_dhsvm.csv      the flow at the four places
snow_against_months.csv     flow and snow in every month, network of pyflwdir
snow_against_heights.csv    the snow by height on three days
snow_against_balance.csv    where the water of the second year went
snow_against_causes.csv     what makes the flow late, network of pyflwdir
snow_faults.csv             the snow without each of the faults alone

About 16 minutes on 4 cores. No other script may use CHI_WORK meanwhile.
"""

import argparse
import os
import re
import sys
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timedelta
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import rasterio  # noqa: E402

import t12_soil as t12  # noqa: E402
import t16_input_set as t16  # noqa: E402
import t18_end_to_end as t18  # noqa: E402
import t20_against_dhsvm as pair  # noqa: E402
import t20_ef5 as t20  # noqa: E402
import t20_snow  # noqa: E402
from crest_again import (FAULTS, Case, Rows, Snow, under_snow,  # noqa: E402
                         water_balance)

from casewright.ef5.check import run_ef5  # noqa: E402
from casewright.standard_case import read_case  # noqa: E402

CLOCK = timedelta(hours=-8)                     # DHSVM's, from UTC
HOURS = 3                                       # of a step
MONTHS = [datetime(1970 + (month > 12), (month - 1) % 12 + 1, 1)
          for month in range(11, 23)]           # the end of each, on CLOCK
BANDS = 0, 1000, 1400, 1800, 9999               # m
DAYS = "1971-04-01", "1971-06-01", "1971-08-01"
SPRING = datetime(1971, 4, 1), datetime(1971, 7, 1)
AT_ONCE = {"under": 1000, "leaki": 1}           # km in a step, and all of it
ALONE = {(): "as EF5 has it", **{(name,): f"without `{name}`"
                                 for name in FAULTS},
         FAULTS: "without the three"}
PASSES = "first", "second"
# Runs of the second program: the snow without these faults, and what else is
# not as in EF5. 0.36 is DHSVM's evapotranspiration over that of EF5.
HIGH = {**t20_snow.CONIFERS, "mfmax": 0.8, "mfmin": 0.3}
CAUSES = {
    "ef5": {}, "published": {"mended": FAULTS},
    "limited": {"limited": True},
    "published_limited": {"mended": FAULTS, "limited": True},
    "published_ten_times_as_fast": {"mended": FAULTS, "faster": 10},
    "at_once": {"at_once": True},
    "published_at_once": {"mended": FAULTS, "at_once": True},
    "high_factors_at_once": {"mended": FAULTS, "at_once": True, "snow": HIGH},
    "high_factors_limited": {"mended": FAULTS, "limited": True, "snow": HIGH},
    "published_less_evaporation": {"mended": FAULTS, "ke": 0.36}}


# ----------------------------- the runs --------------------------------
def configurations(work):
    """Those of t20_snow.py, with a map of DHSVM's snow for every month."""
    found = {engine: run.data
             for engine, run in t20_snow.chiwawa(work).items()}
    for data in found.values():
        data["models"]["dhsvm"]["output"]["maps"] = [{
            "variable": "Snow.Swq",
            "times": [f"{time:%Y-%m-%dT%H:%M}-08:00" for time in MONTHS]}]
    return found


def published_factor(time):
    """The melt factor of Snow-17 as published for the conifers of the table,
    mm/degC in 6 h."""
    known = t20_snow.CONIFERS
    snow = Snow(np.zeros(1), HOURS, ("season",), **known)
    return snow.factor(np.datetime64(time, "s")).item()


def one_factor():
    """The parameters of the run of that name."""
    days = pd.date_range(*SPRING, inclusive="left").to_pydatetime()
    mean = round(float(np.mean([published_factor(day) for day in days])), 2)
    return {**t20_snow.CONIFERS, "mfmin": mean, "mfmax": mean,
            "nmf": t20_snow.CONIFERS["nmf"] * 6 / HOURS}


def alone(ef5, folder, data, snow, mended=None, others=None):
    """Two runs of EF5 without DHSVM, the second from the state of the first.
    ``snow`` has the parameters of the snow, ``others`` those that are not
    the derived ones. With ``mended`` EF5 gets the rain and the melt of the
    second program for its precipitation, and has no snow itself. Returns the
    folder of the second run."""
    settings = {**data["models"]["ef5"]}
    settings["parameters"] = t20.DERIVED | (others or {}) | snow
    if mended is not None:
        settings |= {"snow": "none",
                     "parameters": t20.DERIVED | (others or {})}
        del settings["temperature_lapse_rate"]
    stamp = f"{pair.utc(data['period']['end']):%Y%m%d_%H%M}"
    before = pack = None
    for number in PASSES:
        if before:
            settings["start"] = {"folder": str(before / "states"),
                                 "stamp": stamp}
            del settings["parameters"]["iwu"]
        before = t20.build(folder / number, {
            **data, "models": {"ef5": settings},
            "case": {**data["case"],
                     "output_dir": str(folder / number / "out")}})
        if mended is not None:
            case = Case(before.parent / "standard_case")
            pack = pack or Snow(case.maps["elevation"], HOURS, mended, **snow)
            for end, water in zip(case.ends(), through(case, pack)):
                give(before / "precip" / f"precip_{end.item():%Y%m%d%H}.tif",
                     case.inside, water)
        run_ef5(ef5, before / "control.txt")
    return before


def through(case, snow, look=None):
    """The rain and the melt of a year under ``snow``."""
    return under_snow(case.rows("precipitation"),
                      case.temperature(t20_snow.LAPSE), case.ends(), snow,
                      look)


def give(path, inside, water):
    """Write a grid of the precipitation again with other numbers."""
    def values(numbers):
        numbers[inside] = water
        return numbers
    t20.change(path, values)


def on_the_ground(folder, snow, mended):
    """The snow of the second program at the end of every month of the two
    years, mm, as (year, month, cell). And of the second year: what was lost,
    mm, the most over the basin, mm, its day, and the first day after it with
    less than half of it."""
    case = Case(folder / "standard_case")
    pack = Snow(case.maps["elevation"], HOURS, mended, **snow)
    ends = [end.item() + CLOCK for end in case.ends()]
    years = []
    for _ in PASSES:
        maps, means, before = [], [], float(pack.lost.mean())

        def look(step, *_):
            own = pack.ice + pack.liquid
            means.append(float(own.mean()))
            if ends[step] in MONTHS:
                maps.append(own)
        for _ in through(case, pack, look):
            pass
        years.append(maps)
    top = int(np.argmax(means))
    half = top + int(np.argmax(np.array(means[top:]) < means[top] / 2))
    return np.array(years), {
        "lost": float(pack.lost.mean()) - before, "most": means[top],
        "most_on": ends[top], "half_gone_on": ends[half]}


def cause(folder, mended=(), snow=t20_snow.CONIFERS, faster=1, limited=False,
          at_once=False, ke=1):
    """Two years of the second program with one of CAUSES. Returns what comes
    into the channels in every step of the second, mm over the basin, on
    DHSVM's clock with the time where the step begins; and what is left as
    interflow after each year."""
    case = Case(folder / "standard_case")
    ends, room = case.ends(), 1000 * case.hillside()[1]
    pack = Snow(case.maps["elevation"], HOURS, mended, **snow)

    def twice(rows):
        return Rows(2 * len(ends), rows.shape[1],
                    lambda step: rows.row(step % len(ends)))
    share, after = case.interflow(HOURS, "derived", "derived")
    if at_once:
        share, after = np.ones(len(share)), np.full(len(after), -1)
    table, _, store = water_balance(
        under_snow(twice(case.rows("precipitation")),
                   twice(case.temperature(t20_snow.LAPSE)),
                   np.tile(ends, 2), pack),
        twice(case.rows("reference_evapotranspiration")), HOURS,
        (np.minimum(faster * share, 1), after), **case.soil(),
        im=t20.DERIVED["im"], ke=ke, iwu=t20.DERIVED["iwu"],
        room=room if limited else np.inf)
    _, fast, slow, *_, comes = table
    left = np.cumsum(slow - comes)[[len(ends) - 1, -1]]
    return pd.Series((fast + comes)[len(ends):], pd.DatetimeIndex(ends)
                     - timedelta(hours=HOURS) + CLOCK), {
        "interflow_after_one_year_mm": round(float(left[0]), 1),
        "interflow_after_two_years_mm": round(float(left[1]), 1),
        "cells_above_their_room": int((store > 1.001 * room).sum()),
        "most_in_a_cell_m": round(float(store.max()) / 1000, 1)}


# ----------------------------- the results -----------------------------
def flow(folder, model, places):
    """The flow of a model at these places, m3 in each step, on DHSVM's clock
    with the time where the step begins, without the first days."""
    step = timedelta(hours=HOURS)
    if model == "dhsvm":
        table = t16.flow(folder / "dhsvm")
        names = {place: f"reach_{reach}" if reach else "outlet_1"
                 for place, reach in places.items()}
    else:                       # EF5 has the discharge at the end of a step
        table = t20.discharge(folder / "ef5").astype(float) * 3600 * HOURS
        table.index = pd.to_datetime(table.index) - step + CLOCK
        names = {place: f"reach_{reach}" if reach else "outlet"
                 for place, reach in places.items()}
    begin = datetime(1970, 10, 1) + t18.LEFT_OUT
    return pd.DataFrame({place: table[name]
                         for place, name in names.items()}).loc[begin:]


def flow_rows(engine, runs, places, areas):
    """How each run of EF5 differs from that of DHSVM."""
    old, rows = flow(runs["ef5"], "dhsvm", places), []
    for name, folder in runs.items():
        new = flow(folder, "ef5", places)
        assert new.index.equals(old.index)
        for place, area in areas.items():
            days = [table[place].resample("D").sum() for table in (new, old)]
            rows.append({
                "engine": engine, "run": name, "place": place,
                "km2": round(area, 3), **{
                    f"{model}_mm": round(float(table[place].sum()) / area
                                         / 1000, 1)
                    for model, table in (("dhsvm", old), ("ef5", new))},
                **t12.change(new[place], old[place]),
                "correlation_daily": round(float(
                    np.corrcoef(*days)[0, 1]), 4)})
    return rows


def maps_of_dhsvm(folder, inside):
    """DHSVM's snow on the ground at the end of every month, mm."""
    return 1000 * np.fromfile(folder / "dhsvm" / "output"
                              / "Map.Snow.Swq.bin", "<f4").reshape(
        len(MONTHS), *inside.shape)[:, inside].astype("float64")


def month_rows(case, runs, places, areas, snow):
    """The water that flows out and the snow that is left, mm."""
    rain = pd.Series([float(row.mean()) * HOURS
                      for row in case.rows("precipitation")],
                     pd.DatetimeIndex(case.ends()) - timedelta(hours=HOURS)
                     + CLOCK)
    flows = {"dhsvm": flow(runs["ef5"], "dhsvm", places), **{
        name: flow(folder, "ef5", places) for name, folder in runs.items()}}
    table = pd.DataFrame({name: found.outlet / areas["outlet"] / 1000
                          for name, found in flows.items()})
    table["precipitation"] = rain
    months = table.groupby(table.index.strftime("%Y-%m")).sum()
    return [{"month": month,
             "precipitation_mm": round(row.precipitation, 1),
             **{f"flow_{name}_mm": round(row[name], 1) for name in flows},
             **{f"snow_{name}_mm": round(float(maps[i].mean()), 1)
                for name, maps in snow.items()}}
            for i, (month, row) in enumerate(months.iterrows())]


def cause_rows(runs, places, areas, made):
    """The flow at the outlet with one thing changed at a time: first as EF5
    has it, for the runs that it can do, and then as the second program."""
    def outlet(folder, model):
        return flow(folder, model, places).outlet / areas["outlet"] / 1000
    old, rows = outlet(runs["ef5"], "dhsvm"), []
    for program, tables in (
            ("EF5", {name: (outlet(folder, "ef5"), {})
                     for name, folder in runs.items() if name in CAUSES}),
            ("second program", made)):
        for name, (new, left) in tables.items():
            new = new.loc[old.index[0]:]
            assert new.index.equals(old.index)
            days = [table.resample("D").sum() for table in (new, old)]
            months = [table.groupby(table.index.month).sum()
                      for table in (new, old)]
            rows.append({
                "program": program, "run": name,
                **{key: value for key, value in t12.change(new, old).items()
                   if key in ("all_pct", "nse_daily")},
                "correlation_daily": round(float(
                    np.corrcoef(*days)[0, 1]), 4),
                **{f"{month}_{model}_mm": round(float(table[number]), 1)
                   for month, number in (("may", 5), ("june", 6))
                   for model, table in zip(("ef5", "dhsvm"), months)},
                **left})
    return rows


def height_rows(case, snow):
    """The snow in each band of height on three days, mm."""
    height, rows = case.maps["elevation"], []
    for day in DAYS:
        i = [f"{time:%Y-%m-%d}" for time in MONTHS].index(day)
        for low, high in zip(BANDS, BANDS[1:]):
            here = (height >= low) & (height < high)
            rows.append({
                "day": day, "from_m": max(low, int(height.min())),
                "to_m": min(high, int(np.ceil(height.max()))),
                "share_of_the_basin_pct": round(100 * float(here.mean()), 1),
                **{f"{name}_mm": round(float(maps[i][here].mean()), 1)
                   for name, maps in snow.items()}})
    return rows


def balance_rows(case, engine, folder, lost):
    """Where the water of the second year went, mm over the basin. EF5 does
    not write its evapotranspiration: it is what the rest leaves. That of
    DHSVM is with what the snow gives to the air. ``lost`` is what EF5 loses
    where snow gets ripe, by the second program."""
    ends = case.ends()
    begin = ends[0] - np.timedelta64(HOURS, "h")
    text = (folder / "dhsvm" / "output" / "Mass.Final.Balance").read_text()

    def of_dhsvm(name):
        return float(re.search(
            rf"(?m)^\s*{re.escape(name)}\s*\.+\s+(\S+)$", text)[1])

    def state(name, time):
        with rasterio.open(folder / "ef5" / "states" / (
                f"{name}_{time.item():%Y%m%d_%H%M}.tif")) as src:
            return float(src.read(1)[case.inside].mean())

    def gain(*names):
        return sum(state(name, ends[-1]) - state(name, begin)
                   for name in names)

    def interflow(time):        # the state is in mm / seconds of a step
        return state("kwr_IR", time) * 3600 * HOURS
    table = t20.table(folder / "ef5")
    runoff = float((table.fast + table.slow).sum()) * 3.6 * HOURS
    rain = float(np.sum([row.mean() for row in case.rows("precipitation")])
                 ) * HOURS
    snow = gain("snow17_wi", "snow17_wq")
    area = case.inside.sum() * case.size ** 2 / 1000    # m3 of 1 mm
    own = maps_of_dhsvm(folder.parents[1] / "first" / "out", case.inside)[-1]
    left = maps_of_dhsvm(folder, case.inside)[-1]
    known = {
        "dhsvm": (of_dhsvm("Precip/Inflow"),
                  of_dhsvm("ET") - of_dhsvm("SnowVaporFlux"),
                  t16.flow(folder / "dhsvm").outlet_1.sum() / area,
                  float(left.mean() - own.mean()), 0),
        "ef5": (rain, rain - snow - lost - runoff - gain("crest_SM"),
                t20.discharge(folder / "ef5").outlet.astype(float).sum()
                * 3600 * HOURS / area, snow, lost)}
    return [{"engine": engine, "model": model,
             "precipitation_mm": round(rain, 1),
             "evapotranspiration_mm": round(dry, 1),
             "outflow_mm": round(float(out), 1),
             "more_snow_at_the_end_mm": round(snow, 1),
             "lost_in_the_snow_mm": round(gone, 1),
             "stays_in_soil_and_channels_mm": round(
                 float(rain - dry - out - snow - gone), 1),
             **({} if model == "dhsvm" else {
                 "interflow_at_the_start_mm": round(interflow(begin), 1),
                 "interflow_at_the_end_mm": round(interflow(ends[-1]), 1)})}
            for model, (rain, dry, out, snow, gone) in known.items()]


def fault_rows(made):
    """The snow of the second year without each of the faults alone."""
    rows = []
    for mended, words in ALONE.items():
        maps, said = made[mended]
        means = maps.mean(axis=2)
        rows.append({
            "snow": words, "most_mm": round(said["most"], 1),
            **{day: f"{said[day]:%Y-%m-%d}"
               for day in ("most_on", "half_gone_on")},
            **{f"on_{day}_mm": round(float(means[1][[
                f"{time:%Y-%m-%d}" for time in MONTHS].index(day)]), 1)
               for day in DAYS},
            "left_after_one_year_mm": round(float(means[0][-1]), 2),
            "left_after_two_years_mm": round(float(means[1][-1]), 2),
            "lost_when_ripe_mm": round(said["lost"], 3)})
    return rows


def main():
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("ef5", type=Path)
    parser.add_argument("work", type=Path)
    parser.add_argument("--write", type=Path, metavar="FOLDER")
    args = parser.parse_args()
    ef5, work = args.ef5.resolve(), args.work.resolve()
    os.environ["OMP_NUM_THREADS"] = "1"         # several run at a time
    cases, root = configurations(work), work / "snow_against_dhsvm"
    given, user = dict(t20_snow.CONIFERS), one_factor()
    print("one_factor:", {name: value for name, value in user.items()
                          if value != given[name]}, flush=True)
    first = cases["pyflwdir"]
    with ProcessPoolExecutor(4) as pool:
        both = {engine: pool.submit(pair.two_runs, ef5, root / engine, data,
                                    CLOCK) for engine, data in cases.items()}
        more = {name: pool.submit(alone, ef5, root / name, first, *how)
                for name, how in {
                    "published": (given, FAULTS), "one_factor": (user,),
                    "at_once": (given, None, AT_ONCE),
                    "published_at_once": (given, FAULTS, AT_ONCE)}.items()}
        both = {engine: job.result() for engine, job in both.items()}
        made = {mended: pool.submit(on_the_ground, both["pyflwdir"], given,
                                    mended) for mended in ALONE}
        made["user"] = pool.submit(on_the_ground, both["pyflwdir"], user, ())
        causes = {name: pool.submit(cause, both["pyflwdir"], **how)
                  for name, how in CAUSES.items()}
        more = {name: job.result().parent for name, job in more.items()}
        made = {name: job.result() for name, job in made.items()}
        causes = {name: job.result() for name, job in causes.items()}
    tables = {f"snow_against_{name}": []
              for name in ("dhsvm", "months", "heights", "balance")}
    for engine, folder in both.items():
        case = Case(folder / "standard_case")
        places, areas = pair.places_of(read_case(folder / "standard_case"),
                                       engine, "chiwawa")
        runs = {"ef5": folder, **(more if engine == "pyflwdir" else {})}
        tables["snow_against_dhsvm"] += flow_rows(engine, runs, places, areas)
        # the weather is the same with both networks, and so is the snow
        tables["snow_against_balance"] += balance_rows(
            case, engine, folder, made[()][1]["lost"])
        if engine == "pyflwdir":
            snow = {"dhsvm": maps_of_dhsvm(folder, case.inside),
                    "ef5": made[()][0][1], "published": made[FAULTS][0][1],
                    "one_factor": made["user"][0][1]}
            tables["snow_against_months"] = month_rows(case, runs, places,
                                                       areas, snow)
            tables["snow_against_heights"] = height_rows(case, snow)
            tables["snow_against_causes"] = cause_rows(runs, places, areas,
                                                       causes)
            # the second program has the snow of EF5, in the second year too
            for name in ("ef5", "one_factor"):
                table = t20.table(runs[name] / "ef5").swe
                off = max(abs(table[time - CLOCK] - float(maps.mean()))
                          for time, maps in zip(MONTHS, snow[name]))
                print(f"{name}: the snow of the second program is within "
                      f"{off:.4f} mm of that of the table")
                assert off < 0.1, name
    tables["snow_faults"] = fault_rows(made)
    for name, rows in tables.items():
        print(f"\n{name}\n" + pd.DataFrame(rows).to_string(index=False))
        if args.write:
            args.write.mkdir(parents=True, exist_ok=True)
            pd.DataFrame(rows).to_csv(args.write / f"{name}.csv",
                                      index=False, lineterminator="\n")


if __name__ == "__main__":
    main()
