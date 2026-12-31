"""The check report of Chiwawa with a gauge in it (T23, issue #83).

    (the environment of t23_runs.py)
    python scripts/acceptance/t23_report.py [--look] [--browser CHROMIUM]
        [--reports FOLDER]

Run A of T23 for the water year 2013, the weather of AORC with every default
of the package, made as somebody makes it who has the README: `made` of
t19_report.py. A first run goes through the water year 2012 from a cold start
and leaves its state, and the case begins with it. The flow stands beside that
of USGS 12456500, from the days that the record of T23 has.

2013 was chosen before any flow was compared: of the 22 water years of T23 it
is the one whose measured flow, 1,094 mm, is nearest to their mean, 1,076 mm.

The report has to be what t19_report.py asks of a report (`looked_at`), which
includes that report_again.py finds each of its numbers again. And what it
says of the gauge has to be what t23_gauge.py finds, to the digits of the page,
from the flow of the same run and the days of the gauge that the record has.

Run A of the record is set beside it, without a limit. It is not the same run:
A has gone on for five years when 2013 begins, and this one for one.

--look looks at the report of an earlier start. Two runs of DHSVM of a year
one after the other, about an hour. Exit status 1 if a criterion fails.
"""

import argparse
import shutil
import sys
from datetime import datetime, timedelta
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import t19_report as t19  # noqa: E402
import t23_gauge as gauge  # noqa: E402
import t23_runs as t23  # noqa: E402
from report_again import is_same  # noqa: E402

NAME, YEAR = "chiwawa_gauge", 2013
LEFT_OUT = 5                # days at the start, as a report does by default
RECORD = HERE.parents[1] / "docs" / "audit" / "chiwawa_gauge_2026_12_30"
SCRIPT = t19.SCRIPT.format("t23_report")
# what of the first page is neither passed nor does not apply: PNNL's map of
# the heights ends at the basin, the flow has no limit, and the 0.405 km2 of
# PNNL's channels do not pass the drop test
t19.KNOWN[NAME, "pyflwdir"] = {t19.EDGE: t19.OPEN, t19.FLOWS: t19.OPEN,
                               t19.HEADS: t19.FAILED}
TITLES = {"volume": "All, %", "winter": "Nov to Mar, %",
          "low": "Low flow, %", "high": "High flow, %", "nse": "Daily NSE"}


def configuration(basin, work, year, state):
    """That of run A for one water year. AORC has no hole in 2012 and 2013,
    so nothing is said of gaps."""
    data = basin.configuration_of(t23.RUNS["A"], t23.t16.empty(
        work / f"terrain_{year}"), year, year, None)
    del data["forcing"]["fill_gaps_up_to"]
    there = "PNNL's Chiwawa example, TestCase/Chiwawa/input"
    by = t19.SCRIPT.format("t16_input_set")
    data["dem"] |= {"source": f"{there}/dem.bin, written as a GeoTIFF ({by}); "
                    "PNNL does not say which elevation product it is from",
                    **t19.PNNL}
    data["basin"] |= {"source": f"{there}/mask.bin, its outline, written as "
                      f"a GeoPackage ({by})", **t19.PNNL}
    data["case"]["output_dir"] = "out"
    if state:
        data["models"]["dhsvm"]["start"] = {
            "folder": "../first/out/dhsvm/output", "stamp": state}
    return data


def section(folder):
    """The section `report` of the configuration, with the days of the gauge
    in m3/s in the folder of the case."""
    days = gauge.read(RECORD / "gauge_days.csv", gauge.ALL)
    start, end = t23.period(YEAR, YEAR)
    days = days[(days.index >= start) & (days.index < end)]
    (days["flow_ft3s"] * gauge.FT3).rename("flow").rename(
        index=lambda day: f"{day:%Y-%m-%dT%H:%M}").to_csv(
            folder / "given" / "gauge.csv", index_label="time",
            float_format="%.6g")
    guessed = (days["estimated"] == "yes").sum()
    says = {rule: words for (rule, engine), words in t19.SAYS.items()
            if engine in (None, "pyflwdir")}
    finding, = (item for item in t19.known_findings(
        "chiwawa", "pyflwdir", says) if item["rule"] == "DHSVM-NET-014")
    return {
        "preparation": f"{SCRIPT} makes all of it: the files in given/, the "
        "run before and this case. What it needs is public, and the head of "
        "scripts/acceptance/t23_runs.py says how to get it",
        "wader": "wader.json", "expected_findings": [finding],
        "leave_out_days": LEFT_OUT,
        "flows": [{
            "name": "the gauge", "kind": "gauge", "form": "table",
            "path": "given/gauge.csv", "utc_offset_hours": t23.CLOCK,
            "stamp": "start",
            "source": "USGS 12456500, Chiwawa River near Plain, Washington: "
            "the daily mean discharge (parameter 00060, statistic 00003) from "
            "api.waterdata.usgs.gov, turned from ft\N{SUPERSCRIPT THREE}/s "
            "into m\N{SUPERSCRIPT THREE}/s. A day of the USGS follows summer "
            "time, and here it is taken as one of standard time",
            "version": "as it was sent on 2026-12-30, every day approved; the "
            f"USGS estimated {guessed} of these {len(days)} days",
            "licence": "public domain",
            "points": [{"reach": "outlet", "column": "flow",
                        "drainage_area_km2": round(gauge.GAUGE_KM2, 1)}]}]}


def days_of(folder):
    """The mean flow of each day of a run at the outlet, m3/s."""
    rows = [line.split() for line in (
        folder / "out" / "dhsvm" / "output" / "Streamflow.Only"
        ).read_text().splitlines()[1:]]
    # the first step has no number
    steps = pd.Series([float(row[1]) if len(row) > 1 else float("nan")
                       for row in rows], pd.to_datetime(
        [row[0] for row in rows], format="%m.%d.%Y-%H:%M:%S"))
    return steps.groupby(steps.index.normalize()).mean() \
        / t23.STEP.total_seconds()


def measured(run):
    """What the measures of the page are for a run beside the gauge, by
    t23_gauge.py, from the days of both, m3/s."""
    river = gauge.read(RECORD / "gauge_days.csv", gauge.ALL)[
        "flow_ft3s"] * gauge.FT3
    start, end = t23.period(YEAR, YEAR)
    river = river[(river.index >= start + timedelta(days=LEFT_OUT))
                  & (river.index < end)]
    run = run[river.index]
    winter = river.index.month.isin(gauge.WINTER)
    return {
        "volume": gauge.percent(run.sum(), river.sum()),
        "winter": gauge.percent(run[winter].sum(), river[winter].sum()),
        "low": gauge.percent(run.quantile(0.05), river.quantile(0.05)),
        "high": gauge.percent(gauge.high(run), gauge.high(river)),
        "nse": gauge.nse(run, river)}


def beside_the_record(page, folder):
    """What the report says of the gauge, what t23_gauge.py says of the same
    run and of run A of the record, and where the first two differ."""
    head, line = page.tables["flow_1"]
    said = {key: line[head.index(title)] for key, title in TITLES.items()}
    same = measured(days_of(folder))
    known = measured(gauge.read(RECORD / "days_A.csv", gauge.ALL)["flow_m3s"])
    return [{"measure": title, "report": said[key], "same_run": same[key],
             "run_A": known[key]} for key, title in TITLES.items()], [
        f"{title}: {said[key]} in the report, {same[key]} by t23_gauge.py"
        for key, title in TITLES.items() if not is_same(said[key], same[key])]


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--look", action="store_true")
    parser.add_argument("--browser", metavar="CHROMIUM")
    parser.add_argument("--reports", type=Path, metavar="FOLDER")
    args = parser.parse_args()
    work = t23.WORK / "report" / NAME / "pyflwdir"
    if not args.look:
        basin = t23.Chiwawa()
        state = basin.tag(datetime(YEAR - 1, 10, 1))
        for part, year, begin in (("first", YEAR - 1, None),
                                  ("second", YEAR, state)):
            t19.made(work / part, configuration(basin, work, year, begin), "")
            t23.say(part, year)
    folder = work / "second"
    t19.configured(folder, section(folder))
    row, page, wrong = t19.looked_at(NAME, "pyflwdir", folder, None,
                                     args.browser)
    rows, unlike = beside_the_record(page, folder)
    for table in ([row], rows):
        print(pd.DataFrame(table).to_string(index=False), "\n")
    if args.reports:
        shutil.copy(folder / "out" / "report.html",
                    args.reports / f"{NAME}.html")
    wrong += unlike
    print("\n".join(wrong) or "all criteria are met")
    return 1 if wrong else 0


if __name__ == "__main__":
    sys.exit(main())
