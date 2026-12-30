"""EF5 beside DHSVM, both from one standard case, on Camp Branch (T20).

    export CB_MET=/path/to/met_file.txt       # as for t09_camp_branch_flows.py
    export CB_DHSVM=/path/to/DHSVM
    export CB_GDAL_PYTHON=/usr/bin/python3
    export CB_WORK=~/camp_branch
    export CHI_WORK=~/chiwawa_ef5             # as for t11_chiwawa_flows.py
    python scripts/acceptance/t20_against_dhsvm.py EF5 WORK [--write FOLDER]

EF5 and WORK are those of t20_ef5.py; run that first, it fetches the data.

One configuration names both models, and `casewright build` writes the input
of both from the same standard case. Each routing engine has two:

- `aorc`: that of t20_ef5.py for the water year 2017, with the soil of
  SOLUS100, the vegetation of Annual NLCD, the constants of the example for
  DHSVM and the derived parameters for EF5.
- `stations`: that of `values` in t18_end_to_end.py for 2016 to 2018, with
  the station file, the soil and the vegetation of the present case, whose
  soil is calibrated for DHSVM. EF5 has parameters derived from it, and the
  wind counts as measured at 10 m, because the file does not say where.

Each model runs twice, the second time from its own state at the end of the
first, and the second runs are compared: at the outlet and at the three
reaches of issue #69, whose numbers are in the record of T18. The first five
days are left out.

There is no limit. EF5 has no canopy and no snow here, no parameter of it is
calibrated, and nothing says that DHSVM is right. The tables say how far two
models are apart that get the same terrain, soil and weather.

Of `stations`, whose file is not in this repository, the table has
differences in percent only. against_dhsvm.csv, and for `aorc`
against_dhsvm_months.csv and against_dhsvm_balance.csv. About 9 minutes on 4
cores. No other script may use CB_WORK or CHI_WORK meanwhile.
"""

import argparse
import csv
import os
import re
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor
from datetime import UTC, datetime, timedelta
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import rasterio  # noqa: E402
import yaml  # noqa: E402

import t12_soil as t12  # noqa: E402
import t16_input_set as t16  # noqa: E402
import t18_end_to_end as t18  # noqa: E402
import t20_ef5 as t20  # noqa: E402
from crest_again import Case  # noqa: E402

from casewright.config import template_text  # noqa: E402
from casewright.ef5.check import run_ef5  # noqa: E402
from casewright.standard_case import read_case  # noqa: E402

POINTS = HERE.parents[1] / "docs/audit/end_to_end_2026_12_28/points.csv"
ENGINES = "pyflwdir", "grass"
HOUR = timedelta(hours=1)
CLOCK = -5 * HOUR                               # DHSVM's, from UTC


# ----------------------------- the runs --------------------------------
def aorc(work, engine):
    folder = work / "against_dhsvm" / f"aorc_{engine}"
    data = t20.configuration(work, folder, engine)
    data["models"]["dhsvm"] = {
        **yaml.safe_load(template_text())["models"]["dhsvm"],
        "output": {"streamflow": "all"}}
    return folder, data


def stations(basin, engine):
    folder, data = t18.configuration(basin, engine, "values")
    data["forcing"]["wind_height_m"] = 10       # not known; DHSVM takes the
    #                                             wind as one at 36 m
    data["models"]["ef5"] = {
        "snow": "none", "parameters": dict(t20.DERIVED), "start": "cold",
        "overland_manning_n": 0.1, "output": {"streamflow": "all"}}
    return folder, data


def utc(time):
    """A time of the configuration, which is UTC unless it says otherwise."""
    time = time if isinstance(time, datetime) else datetime.fromisoformat(
        time)
    return time.astimezone(UTC).replace(tzinfo=None) if time.tzinfo else time


def two_runs(ef5, folder, data, clock=CLOCK):
    """Build a case for both models and run them, and once more, each from
    its own state at the end. ``clock`` is that of DHSVM. Returns the folder
    of the second build."""
    end, models, before = utc(data["period"]["end"]), data["models"], None
    for number in ("first", "second"):
        if before:
            models["dhsvm"]["start"] = {
                "folder": str(before / "dhsvm" / "output"),
                "stamp": f"{end + clock:%m.%d.%Y.%H.%M.%S}"}
            models["ef5"]["start"] = {
                "folder": str(before / "ef5" / "states"),
                "stamp": f"{end:%Y%m%d_%H%M}"}
            del models["ef5"]["parameters"]["iwu"]
        data["case"]["output_dir"] = str(folder / number / "out")
        before = t20.build(folder / number, data).parent
        with open(before / "dhsvm" / "log", "w") as log, subprocess.Popen(
                [os.environ["CB_DHSVM"], "INPUT"], cwd=before / "dhsvm",
                stdout=log, stderr=subprocess.STDOUT) as other:
            run_ef5(ef5, before / "ef5" / "control.txt")
        if other.returncode:
            raise SystemExit(f"DHSVM stopped in {before / 'dhsvm'}")
    return before


# ----------------------------- the results -----------------------------
def flows(folder, places):
    """The flow of both models at these places, m3 in each hour, on DHSVM's
    clock with the time where the hour begins. EF5 has the discharge at the
    end of a step."""
    old = t16.flow(folder / "dhsvm")
    new = t20.discharge(folder / "ef5").astype(float) * 3600
    new.index = pd.to_datetime(new.index) - HOUR + CLOCK
    names = {place: ("outlet_1", "outlet") if reach is None
             else (f"reach_{reach}",) * 2 for place, reach in places.items()}
    return [pd.DataFrame({place: table[name[i]] for place, name
                          in names.items()}).loc[new.index[0] + t18.LEFT_OUT:]
            for i, table in enumerate((old, new))]


def places_of(case, engine, basin="camp_branch"):
    """The reaches of T18 and the area that drains through each place, km2.
    The numbers hold as long as the networks are those of T18."""
    known = pd.read_csv(POINTS).query(
        "basin == @basin and engine == @engine").set_index("point")
    outlet, = case.network.outlets.itertuples()
    drained = case.network.reaches.set_index("reach_id").drainage_area
    places, areas = {}, {}
    for place, row in known.iterrows():
        reach = None if place == "outlet" else int(row.new_reach)
        areas[place] = (outlet.drainage_area if reach is None
                        else drained[reach]) / 1e6
        places[place] = reach
        if abs(areas[place] - row.new_km2) > 0.001:
            raise SystemExit(f"{engine}: {place} is not the reach of T18")
    return places, areas


def flow_rows(forcing, engine, folder):
    """How EF5's flow differs from that of DHSVM, %; and for a forcing that
    is public both, mm."""
    places, areas = places_of(read_case(folder / "standard_case"), engine)
    old, new = flows(folder, places)
    rows = []
    for place, area in areas.items():
        depth = {f"{model}_mm": round(float(flow[place].sum()) / area / 1000,
                                      1)
                 for model, flow in (("dhsvm", old), ("ef5", new))}
        days = [flow[place].resample("D").sum() for flow in (new, old)]
        rows.append({
            "forcing": forcing, "engine": engine, "place": place,
            "km2": round(area, 3), **(depth if forcing == "aorc" else {}),
            **t12.change(new[place], old[place]),
            "correlation_daily": round(float(np.corrcoef(*days)[0, 1]), 4)})
    return rows


def month_rows(engine, folder):
    """The water of each month at the outlet, mm; and by how much the first
    run, from the start in the configuration, differs from the second, %."""
    places, areas = places_of(read_case(folder / "standard_case"), engine)
    case = Case(folder / "standard_case")
    table = {"precipitation_mm": pd.Series(
        case.series("precipitation").mean(axis=1),
        pd.DatetimeIndex(case.ends()) - HOUR + CLOCK)}
    for run in (folder, folder.parents[1] / "first" / "out"):
        for model, flow in zip(("dhsvm", "ef5"), flows(run, places)):
            table[f"{run.parent.name}_{model}"] = \
                flow.outlet / areas["outlet"] / 1000
    table = pd.DataFrame(table).loc[flow.index[0]:]
    months = table.groupby(table.index.strftime("%Y-%m")).sum()
    return [{"engine": engine, "month": month,
             "precipitation_mm": round(row.precipitation_mm, 1),
             **{f"{model}_mm": round(row[f"second_{model}"], 1)
                for model in ("dhsvm", "ef5")},
             **{f"{model}_first_run_pct": round(100 * (
                 row[f"first_{model}"] / row[f"second_{model}"] - 1), 1)
                for model in ("dhsvm", "ef5")}}
            for month, row in months.iterrows()]


def balance_rows(engine, folder):
    """Where the water of the year went, mm over the basin. EF5 does not
    write its evapotranspiration: it is what the precipitation has left when
    the runoff and what the soil gained are taken away. That of DHSVM is
    with what the snow gives to the air."""
    case = Case(folder / "standard_case")
    rain = float(case.series("precipitation").sum(axis=0).mean())
    table = t20.table(folder / "ef5")
    runoff = float((table.fast + table.slow).sum()) * 3.6

    def soil(time):
        with rasterio.open(folder / "ef5" / "states" / (
                f"crest_SM_{time:%Y%m%d_%H%M}.tif")) as src:
            return float(src.read(1)[case.inside].mean())

    def of_dhsvm(name):
        text = (folder / "dhsvm" / "output" / "Mass.Final.Balance"
                ).read_text()
        return float(re.search(
            rf"(?m)^\s*{re.escape(name)}\s*\.+\s+(\S+)$", text)[1])
    area = case.inside.sum() * case.size ** 2 / 1000        # m3 of 1 mm
    known = {
        "dhsvm": (of_dhsvm("Precip/Inflow"),
                  of_dhsvm("ET") - of_dhsvm("SnowVaporFlux"),
                  t16.flow(folder / "dhsvm").outlet_1.sum() / area),
        "ef5": (rain, rain - runoff - soil(t20.END) + soil(t20.START),
                t20.discharge(folder / "ef5").outlet.astype(float).sum()
                * 3600 / area)}
    return [{"engine": engine, "model": model,
             "precipitation_mm": round(rain, 1),
             "evapotranspiration_mm": round(dry, 1),
             "outflow_mm": round(float(flow), 1),
             "stays_in_the_basin_mm": round(float(rain - dry - flow), 1)}
            for model, (rain, dry, flow) in known.items()]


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
    basin = t18.CampBranch()
    cases = {("stations", engine): stations(basin, engine)
             for engine in ENGINES} | {
                 ("aorc", engine): aorc(work, engine) for engine in ENGINES}
    with ProcessPoolExecutor(len(cases)) as pool:
        jobs = {name: pool.submit(two_runs, ef5, *case)
                for name, case in cases.items()}
        folders = {name: job.result() for name, job in jobs.items()}
    tables = {"against_dhsvm": [], "against_dhsvm_months": [],
              "against_dhsvm_balance": []}
    for (forcing, engine), folder in sorted(folders.items()):
        tables["against_dhsvm"] += flow_rows(forcing, engine, folder)
        if forcing == "aorc":
            tables["against_dhsvm_months"] += month_rows(engine, folder)
            tables["against_dhsvm_balance"] += balance_rows(engine, folder)
    for name, rows in tables.items():
        print(f"\n{name}\n" + pd.DataFrame(rows).fillna("").to_string(
            index=False))
        if args.write:
            args.write.mkdir(parents=True, exist_ok=True)
            with open(args.write / f"{name}.csv", "w", newline="") as file:
                writer = csv.DictWriter(file, list(rows[0]),
                                        lineterminator="\n")
                writer.writeheader()
                writer.writerows(rows)


if __name__ == "__main__":
    main()
