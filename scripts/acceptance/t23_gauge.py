"""The flow of Chiwawa in DHSVM beside the gauge of the USGS (T23).

    python scripts/acceptance/t23_gauge.py FOLDER

FOLDER has the files of the days, which `t23_runs.py days FOLDER` writes:

    gauge_days.csv       USGS 12456500, daily mean flow, ft3/s as it was sent
    days_RUN.csv         the runs A to F of issue #83, C_in_rows, and the
                         eleven that were added after the comparison
    weather_months.csv   the precipitation of AORC and of PNNL's tables
    station_days.csv     three SNOTEL stations, inches
    trinity_days.csv     the snow of A, C and D in the cell of one of them

This script makes every table of the record from them, without a run and
without a network, and writes them into the same folder:

    volume.csv           mm a year: the year, November to March, each month
    fit.csv              NSE and KGE of the single days
    years.csv            each water year by itself
    low_high.csv         the days with little and with much water
    time.csv             whether the water comes early or late
    water.csv            where the water of each run goes
    shading.csv          a run with terrain shading beside the same one
                         without it (SHADED): PNNL's example as it is (E);
                         with its weather no longer three hours late and no
                         old snow at the start (E_mended); that with maps of
                         the shading that keep the sunlight of the basin
                         (E_right_maps); and C and A, which have the default
                         values, with the same maps, with maps that owe
                         nothing to PNNL's programs (C_own_maps, A_own_maps),
                         and C also with those that come with the example
                         (C_pnnl_maps)
    rain_check.csv       the precipitation of A, B and F against AORC, read
                         with GDAL alone
    rows_check.csv       C in the pieces of A against C without a stop
    rows_of_a.csv        A in two years that begin a row against A_goes_on,
                         which begins them where the row before ended
    station_rain.csv     the weather beside what the stations measured
    station_snow.csv     the snow at Trinity
    station_gaps.csv     the water years that a station does not have whole

How things are counted:

- mm are the flow over the area that belongs to it: the 440.3 km2 of the
  gauge, the 445.95 km2 of the basin of the case.
- A water year has the number of the calendar year in which it ends.
- NSE is that of Nash and Sutcliffe, KGE that of Gupta et al. (2009):
  1 - sqrt((r - 1)^2 + (a - 1)^2 + (b - 1)^2), with r the correlation, a the
  standard deviation of the run over that of the gauge, and b the mean of the
  run over that of the gauge.
- `measured` are the days without those that the USGS estimated.
- `calendar` is no run but the yardstick: the mean of the other 21 years on
  the same day of the calendar, from the gauge itself. On February 29 it is
  the mean of the days before and after.
- low is the 5th percentile of the days, high the water of the days that
  reach the 99th percentile, each series with its own days.
- half is the day by which half of the water of the year has passed.
- late_by_days is how many days earlier the run would have to come to
  correlate best with the gauge; a negative number says that it is early.
- shading.csv has mm a year for the year, the winter, the months and what
  evaporates, the mean of the years for the snow at the end of May and of
  June, and mm in all for the highest 1% of the days. A number of a year is
  that of the year alone, and `snow left` is what lies in the basin at its end.
  Both runs have the years of the one with terrain shading. A percent of
  nothing is nan.

Exit status 1 if a criterion of issue #83 that these tables show is not met:
the rows change a year of C by more than 0.1%, or the precipitation of a year
of A, B or F is not that of AORC within 0.1%. How well the flow fits is no
criterion.
"""

import argparse
import io
import json
from pathlib import Path

import numpy as np
import pandas as pd

FT3 = 0.3048 ** 3                       # m3
INCH = 25.4                             # mm
GAUGE_KM2 = 170 * 1.609344 ** 2         # 170 square miles, by the USGS
BASIN_KM2 = 55056 * 0.0081              # 55,056 cells of 90 m
WINTER = 11, 12, 1, 2, 3
MONTHS = ("October", "November", "December", "January", "February", "March",
          "April", "May", "June", "July", "August", "September")
ALL, SIX = (1992, 2013), (1998, 2003)
# a run with terrain shading, and the one that is the same without it
SHADED = {"E": "E_no_shading", "E_mended": "E_mended_no_shading",
          "E_right_maps": "E_mended_no_shading",
          "C_pnnl_maps": "C", "C_right_maps": "C", "C_own_maps": "C",
          "A_right_maps": "A", "A_own_maps": "A"}
RUNS = {"A": ALL, "B": SIX, "C": ALL, "D": ALL, "E": ALL, "F": SIX,
        **dict.fromkeys(("E_no_shading", "E_clock", "E_mended",
                         "E_right_maps", "E_mended_no_shading",
                         "C_pnnl_maps", "C_right_maps", "C_own_maps"), ALL),
        "A_right_maps": SIX, "A_own_maps": SIX}
SPANS = {ALL: tuple(name for name in RUNS if RUNS[name] == ALL),
         SIX: tuple(RUNS)}
GOES_ON = 2004, 2009                    # the years of A_goes_on
STATIONS = "trinity", "lyman_lake", "pope_ridge"
OF_TRINITY = 2011, 2013                 # it measures since August 2010
FARTHEST = 60                           # days, for the best shift
WITHIN = 0.1                            # percent, rain_check and rows_check
# decimals of each column, by the end of its name
DECIMALS = {"_mm": 1, "_pct": 1, "nse": 3, "kge": 3, "correlation": 3,
            "spread": 3, "volume": 3, "_day_mm": 3, "changed_pct": 3,
            "_days_later": 1}


# ----------------------------- what is read ----------------------------
def period(first, last):
    """The days of some water years."""
    return pd.date_range(f"{first - 1}-10-01", f"{last}-09-30", name="day")


def checked(table, days, what):
    """The table, if it has each of these days once and no other."""
    twice = table.index[table.index.duplicated()]
    for said, found in (("is there twice", twice),
                        ("is missing", days.difference(table.index)),
                        ("does not belong there",
                         table.index.difference(days))):
        if len(found):
            raise SystemExit(f"{what}: {found[0]:%Y-%m-%d} {said}; "
                             f"{len(found)} such days")
    return table.sort_index()


def gauge_table(content, days):
    """The days of the gauge from what the USGS sends: the flow as it is
    written there, and whether it was estimated."""
    rows = [item["properties"] for item in json.loads(content)["features"]]
    table = pd.DataFrame(rows)
    for column, wanted in (
            ("monitoring_location_id", "USGS-12456500"),
            ("parameter_code", "00060"), ("statistic_id", "00003"),
            ("unit_of_measure", "ft^3/s"), ("approval_status", "Approved")):
        if set(table[column]) != {wanted}:
            raise SystemExit(f"the gauge: {column} is "
                             f"{sorted(set(table[column]))}, not {wanted}")
    said = table["qualifier"].map(lambda words: ",".join(words or []))
    if set(said) - {"", "ESTIMATED"}:
        raise SystemExit(f"the gauge: qualifiers {sorted(set(said))}")
    table = pd.DataFrame({
        "flow_ft3s": table["value"].to_numpy(),
        "estimated": np.where(said == "ESTIMATED", "yes", "")},
        pd.DatetimeIndex(pd.to_datetime(table["time"]), name="day"))
    return checked(table, days, "the gauge")


def station_table(text, name):
    """The days of a SNOTEL station from what NOAA's GHCN-Daily has of it:
    the snow at the end of the day and the precipitation of the day, and the
    values that NOAA's checks doubt. The station measures tenths of an inch.
    GHCN-Daily has them in tenths of mm without the rest, and here they are
    inches again. A doubted value stays: the gauge of these stations adds up,
    and what it holds back on one day it has on another."""
    table = pd.read_csv(io.StringIO(text), dtype=str, keep_default_na=False)
    table["day"] = pd.to_datetime(table["DATE"], format="%Y%m%d")
    found, doubted = {}, []
    for key, element in (("snow", "WESD"), ("precipitation", "PRCP")):
        rows = table[table["ELEMENT"] == element].set_index("day")
        if set(rows["S_FLAG"]) != {"T"}:
            raise SystemExit(f"{name}: {element} is not from SNOTEL alone")
        exact = rows["DATA_VALUE"].astype(float) / 254
        inches = exact.round(1)
        if (abs(exact - inches) > 0.003).any():
            raise SystemExit(f"{name}: {element} is not in tenths of an inch")
        found[f"{name}_{key}_in"] = inches
        doubted += [{"station": name, "day": day, "what": key,
                     "inches": inches[day], "flag": flag}
                    for day, flag in rows["Q_FLAG"].items() if flag]
    return pd.DataFrame(found), doubted


def read(path, years=None):
    """A file of days. With ``years``, each day of these water years has to
    be there once."""
    table = pd.read_csv(path, index_col="day")
    table.index = pd.to_datetime(table.index, format="%Y-%m-%d")
    return table if years is None else checked(table, period(*years),
                                               path.name)


def mm(m3s, km2):
    """A mean flow of a day as mm over an area."""
    return m3s * 86400 / (km2 * 1000)


class Days:
    """Everything that a folder has, in mm."""

    def __init__(self, folder):
        folder = Path(folder)
        gauge = read(folder / "gauge_days.csv", ALL)
        self.gauge = mm(gauge["flow_ft3s"] * FT3, GAUGE_KM2)
        self.measured = gauge["estimated"] != "yes"
        self.runs = {name: read(folder / f"days_{name}.csv", years)
                     for name, years in {**RUNS, "C_in_rows": ALL}.items()}
        path = folder / "days_A_goes_on.csv"
        self.runs["A_goes_on"] = checked(read(path), pd.DatetimeIndex(
            np.concatenate([period(year, year) for year in GOES_ON])),
            path.name)
        for table in self.runs.values():
            table["flow_mm"] = mm(table["flow_m3s"], BASIN_KM2)
        for name, table in (("the gauge", self.gauge), *self.runs.items()):
            if table.isna().any(axis=None):
                raise SystemExit(f"{name}: a day without a number")
        self.flows = {name: self.runs[name]["flow_mm"] for name in RUNS}
        self.flows["calendar"] = calendar(self.gauge)
        self.weather = read(folder / "weather_months.csv")
        self.stations = self.trinity = None
        if (folder / "station_days.csv").exists():
            self.stations = read(folder / "station_days.csv", ALL)
            self.trinity = read(folder / "trinity_days.csv", OF_TRINITY)


def water_year(index):
    return index.year + (index.month >= 10)


def calendar(gauge):
    """The mean of the other years on the same day of the calendar."""
    key = gauge.index.strftime("%m-%d")
    same = gauge.groupby(key)
    found = (same.transform("sum") - gauge) / (same.transform("count") - 1)
    leap = np.flatnonzero(key == "02-29")
    found.iloc[leap] = (found.iloc[leap - 1].to_numpy()
                        + found.iloc[leap + 1].to_numpy()) / 2
    return found


# ----------------------------- the measures ----------------------------
def percent(new, old):
    return 100 * (new / old - 1) if old else np.nan


def nse(run, gauge):
    return 1 - ((run - gauge) ** 2).sum() / (
        (gauge - gauge.mean()) ** 2).sum()


def kge(run, gauge):
    """KGE and its three parts: correlation, spread, volume."""
    parts = (np.corrcoef(run, gauge)[0, 1], run.std() / gauge.std(),
             run.mean() / gauge.mean())
    return 1 - np.sqrt(sum((part - 1) ** 2 for part in parts)), *parts


def half_day(flow):
    """The first day by which half of the water has passed."""
    passed = flow.cumsum()
    return (passed >= passed.iloc[-1] / 2).idxmax()


def high(flow):
    return flow[flow >= flow.quantile(0.99)].sum()


def late_by(run, gauge):
    """By how many days the run comes late: the shift with the highest
    correlation, and that correlation."""
    one, other = run.to_numpy(), gauge.to_numpy()

    def moved(days):
        # the run ``days`` later than the gauge
        late, early = max(days, 0), max(-days, 0)
        return np.corrcoef(one[late:len(one) - early],
                           other[early:len(other) - late])[0, 1]
    found = {days: moved(days) for days in range(-FARTHEST, FARTHEST + 1)}
    best = max(found, key=found.get)
    return best, found[best]


# ----------------------------- the tables ------------------------------
def parts_of(flow, years):
    """mm a year of a span, of its winters and of each month."""
    count = years[1] - years[0] + 1
    month = flow.index.month
    found = {"year": flow.sum(), "Nov-Mar": flow[month.isin(WINTER)].sum()}
    for i, name in enumerate(MONTHS):
        found[name] = flow[month == (i + 9) % 12 + 1].sum()
    return {part: total / count for part, total in found.items()}


def spans(data, more=()):
    """Every run with every span of years that it has."""
    for years, names in SPANS.items():
        days = period(*years)
        for name in (*names, *more):
            yield name, years, data.flows[name][days], data.gauge[days]


def text(years):
    return f"{years[0]}-{years[1]}"


def volume(data):
    rows = []
    for name, years, run, gauge in spans(data):
        old = parts_of(gauge, years)
        rows += [{"run": name, "years": text(years), "part": part,
                  "gauge_mm": old[part], "run_mm": new,
                  "difference_mm": new - old[part],
                  "difference_pct": percent(new, old[part])}
                 for part, new in parts_of(run, years).items()]
    return rows


def fit(data):
    rows = []
    for name, years, run, gauge in spans(data, ("calendar",)):
        for days, which in (("all", slice(None)),
                            ("measured", data.measured[gauge.index])):
            a, b = run[which], gauge[which]
            whole, correlation, spread, share = kge(a, b)
            rows.append({"run": name, "years": text(years), "days": days,
                         "number": len(b), "nse": nse(a, b), "kge": whole,
                         "correlation": correlation, "spread": spread,
                         "volume": share})
    return rows


def of_a_year(run, gauge, before=""):
    """NSE, and KGE with its three parts."""
    whole, correlation, spread, share = kge(run, gauge)
    return {f"{before}{name}": value for name, value in (
        ("nse", nse(run, gauge)), ("kge", whole),
        ("correlation", correlation), ("spread", spread), ("volume", share))}


def each_year(data):
    rows = []
    for name in (*RUNS, "calendar"):
        for year, run in data.flows[name].groupby(
                water_year(data.flows[name].index)):
            gauge = data.gauge[run.index]
            sure = data.measured[run.index]
            halves = half_day(gauge), half_day(run)
            rows.append({
                "run": name, "water_year": year, "gauge_mm": gauge.sum(),
                "run_mm": run.sum(),
                "difference_pct": percent(run.sum(), gauge.sum()),
                **of_a_year(run, gauge), "measured_days": sure.sum(),
                **of_a_year(run[sure], gauge[sure], "measured_"),
                "gauge_largest_day": f"{gauge.idxmax():%Y-%m-%d}",
                "gauge_largest_day_mm": gauge.max(),
                "run_largest_day": f"{run.idxmax():%Y-%m-%d}",
                "run_largest_day_mm": run.max(),
                "largest_difference_pct": percent(run.max(), gauge.max()),
                "gauge_half": f"{halves[0]:%Y-%m-%d}",
                "run_half": f"{halves[1]:%Y-%m-%d}",
                "half_later": (halves[1] - halves[0]).days})
    return rows


def low_high(data):
    return [{"run": name, "years": text(years),
             "gauge_low_day_mm": gauge.quantile(0.05),
             "run_low_day_mm": run.quantile(0.05),
             "low_difference_pct": percent(run.quantile(0.05),
                                           gauge.quantile(0.05)),
             "gauge_high_mm": high(gauge), "run_high_mm": high(run),
             "high_difference_pct": percent(high(run), high(gauge))}
            for name, years, run, gauge in spans(data)]


def times(data):
    rows = []
    for name, years, run, gauge in spans(data):
        later = [(half_day(part) - half_day(gauge[part.index])).days
                 for _, part in run.groupby(water_year(run.index))]
        days, best = late_by(run, gauge)
        rows.append({"run": name, "years": text(years),
                     "mean_half_days_later": np.mean(later),
                     "earliest_half": min(later), "latest_half": max(later),
                     "late_by_days": days, "moved_correlation": best,
                     "correlation": np.corrcoef(run, gauge)[0, 1]})
    return rows


def water(data):
    """Where the water of a run goes, and what the gauge leaves of its
    precipitation."""
    rows = []
    for name in RUNS:
        table = data.runs[name].assign(gauge_mm=data.gauge)
        years = table.groupby(water_year(table.index)).sum()
        for year, one in [*years.iterrows(), ("mean", years.mean())]:
            rows.append({
                "run": name, "water_year": year,
                **{key: one[key] for key in (
                    "precipitation_mm", "evapotranspiration_mm", "flow_mm",
                    "storage_change_mm")},
                "rest_mm": one["precipitation_mm"] - one[
                    "evapotranspiration_mm"] - one["flow_mm"]
                - one["storage_change_mm"],
                "gauge_mm": one["gauge_mm"],
                "left_by_the_gauge_mm":
                    one["precipitation_mm"] - one["gauge_mm"]})
    return rows


def shading(data):
    """What a run has with terrain shading and without it, in the years of
    the one with it."""
    rows = []
    for name, bare in SHADED.items():
        days, found = period(*RUNS[name]), []
        day = days.strftime("%m-%d")
        for run in (name, bare):
            flow, table = data.flows[run][days], data.runs[run].loc[days]
            years = flow.groupby(water_year(days)).sum()
            snow = table["snow_mm"]
            found.append({
                **parts_of(flow, RUNS[name]), "highest 1%": high(flow),
                "evaporates":
                    table["evapotranspiration_mm"].sum() / len(years),
                "snow at the end of May": snow[day == "05-31"].mean(),
                "snow at the end of June": snow[day == "06-30"].mean(),
                **{f"snow left {year}": snow[f"{year}-09-30"]
                   for year in RUNS[name]},
                **{str(year): mm for year, mm in years.items()}})
        old, new = found
        rows += [{"run": name, "part": part, "with_mm": old[part],
                  "without_mm": new[part],
                  "difference_pct": percent(new[part], old[part])}
                 for part in old]
    return rows


def rain_check(data):
    """The precipitation of the runs with AORC against AORC by GDAL."""
    months = data.weather["aorc_basin_mm"]
    whole = months.groupby(water_year(months.index)).sum()
    rows = []
    for name in ("A", "B", "F"):
        rain = data.runs[name]["precipitation_mm"]
        for year, run in rain.groupby(water_year(rain.index)).sum().items():
            rows.append({"run": name, "water_year": year, "run_mm": run,
                         "aorc_mm": whole[year],
                         "changed_pct": percent(run, whole[year])})
    return rows


def in_rows(data, without, within):
    """What the rows do to the flow of each year of the first run."""
    whole, rows = (flow.groupby(water_year(flow.index)).sum() for flow in (
        data.runs[name]["flow_mm"] for name in (without, within)))
    return [{"water_year": year, "without_a_stop_mm": whole[year],
             "in_rows_mm": rows[year],
             "changed_pct": percent(rows[year], whole[year])}
            for year in whole.index]


def rows_check(data):
    """What the rows and the pieces of A do to the flow of C."""
    return in_rows(data, "C", "C_in_rows")


def rows_of_a(data):
    """What they do to A itself, in two years that begin a row."""
    return in_rows(data, "A_goes_on", "A")


def station_rain(data):
    """The precipitation of AORC and of PNNL's nearest table in the years
    for which a station has every day."""
    rows, month = [], data.weather.index.month
    for name in STATIONS:
        days = data.stations[f"{name}_precipitation_in"] * INCH
        for part, which in (("year", np.ones(len(days), bool)),
                            ("Nov-Mar", days.index.month.isin(WINTER))):
            years = days[which].groupby(water_year(days.index[which]))
            measured = years.sum()[years.apply(lambda v: v.notna().all())]
            known = measured.index
            weather = data.weather[month.isin(WINTER) | (part == "year")]
            weather = weather.groupby(water_year(weather.index)).sum()
            table = pd.DataFrame({"measured_mm": measured, **{
                f"{key}_mm": weather[f"{key}_{name}_mm"][known]
                for key in ("aorc", "pnnl")}})
            for year, one in [*table.iterrows(), ("mean", table.mean())]:
                rows.append({
                    "station": name, "part": part, "water_year": year,
                    "number": len(known) if year == "mean" else 1,
                    "measured_mm": one["measured_mm"], **{
                        column: value for key in ("aorc", "pnnl")
                        for column, value in (
                            (f"{key}_mm", one[f"{key}_mm"]),
                            (f"{key}_difference_pct", percent(
                                one[f"{key}_mm"], one["measured_mm"])))}})
    return rows


def station_gaps(data):
    """The water years that station_rain leaves out, and the days that are
    missing. Trinity has none before August 2010."""
    rows = []
    for name in STATIONS:
        days = data.stations[f"{name}_precipitation_in"].isna()
        rows += [{"station": name, "water_year": year, "missing_days": count}
                 for year, count in days.groupby(water_year(
                     days.index)).sum().items() if count]
    return rows


def station_snow(data):
    """The snow at Trinity at the end of the day: the largest amount and the
    first day after it without snow."""
    series = {"measured": data.stations["trinity_snow_in"] * INCH}
    for name, snow in data.trinity.items():
        series[name[0]] = snow
    rows = []
    for year in range(OF_TRINITY[0], OF_TRINITY[1] + 1):
        days = period(year, year)
        for name, snow in series.items():
            snow = snow[days]
            if snow.isna().any():
                raise SystemExit(f"{name}: no snow for a day of {year}")
            top = snow.idxmax()
            gone = snow.index[(snow.index > top) & (snow < 0.5)]
            if gone.empty:
                raise SystemExit(f"{name}: the snow of {year} does not go")
            rows.append({"water_year": year, "series": name,
                         "largest_mm": snow.max(),
                         "largest_day": f"{top:%Y-%m-%d}",
                         "gone_day": f"{gone[0]:%Y-%m-%d}"})
    return rows


TABLES = {"volume": volume, "fit": fit, "years": each_year,
          "low_high": low_high, "time": times, "water": water,
          "shading": shading, "rain_check": rain_check,
          "rows_check": rows_check, "rows_of_a": rows_of_a}
OF_THE_STATIONS = {"station_rain": station_rain,
                   "station_snow": station_snow,
                   "station_gaps": station_gaps}


def tables_of(data):
    """{name of a table: its rows}."""
    wanted = {**TABLES, **(OF_THE_STATIONS if data.stations is not None
                           else {})}
    return {name: make(data) for name, make in wanted.items()}


def printed(column, value):
    """A number with the decimals of its column."""
    if isinstance(value, (str, int, np.integer)):
        return str(value)
    ends = [end for end in DECIMALS if column.endswith(end)]
    return f"{value:.{DECIMALS[max(ends, key=len)]}f}"


def write(tables, folder):
    for name, rows in tables.items():
        lines = [",".join(rows[0])] + [",".join(
            printed(column, value) for column, value in row.items())
            for row in rows]
        (Path(folder) / f"{name}.csv").write_text("\n".join(lines) + "\n")


def failures(tables):
    """The criteria that these tables show and that are not met."""
    return [f"{name}: {row} is not within {WITHIN}%"
            for name in ("rain_check", "rows_check") for row in tables[name]
            if not abs(row["changed_pct"]) <= WITHIN]


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("folder", type=Path)
    folder = parser.parse_args().folder
    tables = tables_of(Days(folder))
    write(tables, folder)
    for name in tables:
        print(f"\n{name}\n" + pd.read_csv(folder / f"{name}.csv").to_string(
            index=False))
    wrong = failures(tables)
    for line in wrong:
        print("FAILED:", line)
    if wrong:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
