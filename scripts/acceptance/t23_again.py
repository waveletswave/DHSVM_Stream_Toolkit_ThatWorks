"""Every table of T23 a second time, by other code.

    python scripts/acceptance/t23_again.py FOLDER

Takes the files of the days in FOLDER, works out each number that
t23_gauge.py has written there, and compares the two. No line comes from that
script or from the package, and nothing but the standard library is used. A
printed number is right if it is this one, rounded to the decimals that are
printed. A row that is missing, or one too many, is wrong as well.

Exit status 1 if anything is wrong.
"""

import csv
import math
import sys
from datetime import date, timedelta
from operator import mul
from pathlib import Path

ONE_DAY = timedelta(1)
SECONDS = 24 * 3600
CUBIC_FOOT = 0.028316846592             # m3
SQUARE_MILE = 2589988.110336            # m2
AREA_OF_GAUGE = 170 * SQUARE_MILE
AREA_OF_BASIN = 55056 * 90 * 90
NAMES = ("January February March April May June July August September "
         "October November December").split()
COLD = {"January", "February", "March", "November", "December"}
LONG, SHORT = "1992-2013", "1998-2003"
# a run with terrain shading: the same without it
BARE = {"E": "E_no_shading", "E_mended": "E_mended_no_shading",
        "E_right_maps": "E_mended_no_shading", "C_pnnl_maps": "C",
        "C_right_maps": "C", "C_own_maps": "C", "A_right_maps": "A",
        "A_own_maps": "A"}
EVERY = [*"ABCDEF", "E_clock", *sorted({*BARE, *BARE.values()} - {*"ACE"})]
SIX_YEARS = "B", "F", "A_right_maps", "A_own_maps"
WITH = {LONG: [name for name in EVERY if name not in SIX_YEARS],
        SHORT: EVERY}
PLACES = "trinity", "lyman_lake", "pope_ridge"


class Wrong(Exception):
    """Something in the files of the days that must not be."""


# ----------------------------- the files -------------------------------
def rows_in(path):
    with open(path, newline="") as lines:
        return list(csv.DictReader(lines))


def numbers(path, column, first, last):
    """[(day, number)] of a file of days, from one day to another. An empty
    field is None."""
    expected, found = date(*first), []
    for row in rows_in(path):
        day = date.fromisoformat(row["day"])
        if day != expected:
            raise Wrong(f"{path.name}: {day} where {expected} belongs")
        found.append((day, float(row[column]) if row[column] else None))
        expected += ONE_DAY
    if expected != date(*last) + ONE_DAY:
        raise Wrong(f"{path.name}: it ends before {expected}")
    return found


def year_of(day):
    """The water year of a day."""
    return day.year + 1 if day.month > 9 else day.year


def ends(years):
    first, last = map(int, years.split("-"))
    return (first - 1, 10, 1), (last, 9, 30)


def years_of(name):
    """The years that a run has."""
    return SHORT if name in SIX_YEARS else LONG


class Files:
    def __init__(self, folder):
        self.folder = folder = Path(folder)
        self.gauge = [
            (day, feet * CUBIC_FOOT * SECONDS / AREA_OF_GAUGE * 1000)
            for day, feet in numbers(folder / "gauge_days.csv", "flow_ft3s",
                                     *ends(LONG))]
        self.guessed = {date.fromisoformat(row["day"]) for row in rows_in(
            folder / "gauge_days.csv") if row["estimated"]}
        self.flow = {name: self.of(name, "flow_m3s", SECONDS / AREA_OF_BASIN
                                   * 1000) for name in [*EVERY, "C_in_rows"]}
        # two water years with a gap between them
        path = folder / "days_A_goes_on.csv"
        lines = [(date.fromisoformat(row["day"]), float(row["flow_m3s"]))
                 for row in rows_in(path)]
        if [day for day, _ in lines] != [
                date(year - 1, 10, 1) + i * ONE_DAY
                for year, many in ((2004, 366), (2009, 365))
                for i in range(many)]:
            raise Wrong(f"{path.name}: not the days of two water years")
        self.flow["A_goes_on"] = [
            (day, flow * SECONDS / AREA_OF_BASIN * 1000)
            for day, flow in lines]
        self.flow["calendar"] = self.of_the_calendar()
        self.stations = {}
        if (folder / "station_days.csv").exists():
            for column in (*(f"{place}_precipitation_in" for place in PLACES),
                           "trinity_snow_in"):
                self.stations[column] = [
                    (day, None if inches is None else inches * 25.4)
                    for day, inches in numbers(folder / "station_days.csv",
                                               column, *ends(LONG))]

    def of(self, name, column, factor=1):
        """A column of the days of a run."""
        return [(day, number * factor) for day, number in numbers(
            self.folder / f"days_{name}.csv", column, *ends(years_of(name)))]

    def of_the_calendar(self):
        """What the other years have on the same day, in the mean."""
        by_day = {}
        for day, water in self.gauge:
            by_day.setdefault((day.month, day.day), {})[day.year] = water
        found = {}
        for day, _ in self.gauge:
            others = [water for year, water in by_day[
                day.month, day.day].items() if year != day.year]
            found[day] = math.fsum(others) / len(others)
        for day in found:
            if (day.month, day.day) == (2, 29):
                found[day] = (found[day - ONE_DAY] + found[day + ONE_DAY]) / 2
        return sorted(found.items())

    def pair(self, name, years=None, year=None):
        """[(day, run, gauge)] of a span or of one water year."""
        gauge = dict(self.gauge)
        found = [(day, run, gauge[day]) for day, run in self.flow[name]]
        if year:
            return [line for line in found if year_of(line[0]) == year]
        first, last = (date(*day) for day in ends(years))
        return [line for line in found if first <= line[0] <= last]


# ----------------------------- the numbers -----------------------------
def mean(numbers):
    numbers = list(numbers)
    return math.fsum(numbers) / len(numbers)


def deviation(numbers, about):
    return math.fsum((number - about) ** 2 for number in numbers)


def together(run, gauge):
    """The correlation of two series, from their sums and products."""
    def about(one, other):
        return sum(map(mul, one, other)) - sum(one) * sum(other) / len(one)
    return about(run, gauge) / math.sqrt(about(run, run)
                                         * about(gauge, gauge))


def nash(run, gauge):
    return 1 - math.fsum((x - y) ** 2 for x, y in zip(run, gauge)
                         ) / deviation(gauge, mean(gauge))


def gupta(run, gauge):
    a, b = mean(run), mean(gauge)
    r = together(run, gauge)
    spread = math.sqrt(deviation(run, a) / deviation(gauge, b))
    return 1 - math.hypot(r - 1, spread - 1, a / b - 1), r, spread, a / b


def percentile(numbers, share):
    """Between two of the sorted numbers in a straight line."""
    ordered = sorted(numbers)
    place = share * (len(ordered) - 1)
    below = int(place)
    above = min(below + 1, len(ordered) - 1)
    return ordered[below] + (place - below) * (ordered[above]
                                               - ordered[below])


def upper(numbers):
    limit = percentile(numbers, 0.99)
    return math.fsum(number for number in numbers if number >= limit)


def middle(days, numbers):
    """The day by which half of the water has passed."""
    half, passed = math.fsum(numbers) / 2, 0.0
    for day, number in zip(days, numbers):
        passed += number
        if passed >= half:
            return day


def more(new, old):
    return (new - old) / old * 100 if old else math.nan


# ----------------------------- the tables ------------------------------
# Each gives {what names a row: {column: number or word}}.
def volume(files):
    found = {}
    for years, names in WITH.items():
        count = int(years[5:]) - int(years[:4]) + 1
        for name in names:
            lines = files.pair(name, years)
            for part in ("year", "Nov-Mar", *NAMES):
                chosen = [line for line in lines if part == "year"
                          or NAMES[line[0].month - 1] == part
                          or part == "Nov-Mar"
                          and NAMES[line[0].month - 1] in COLD]
                run = math.fsum(line[1] for line in chosen) / count
                gauge = math.fsum(line[2] for line in chosen) / count
                found[name, years, part] = {
                    "gauge_mm": gauge, "run_mm": run,
                    "difference_mm": run - gauge,
                    "difference_pct": more(run, gauge)}
    return found


def fit(files):
    found = {}
    for years, names in WITH.items():
        for name in [*names, "calendar"]:
            for days in ("all", "measured"):
                lines = [line for line in files.pair(name, years)
                         if days == "all" or line[0] not in files.guessed]
                _, run, gauge = zip(*lines)
                whole, r, spread, share = gupta(run, gauge)
                found[name, years, days] = {
                    "number": len(lines), "nse": nash(run, gauge),
                    "kge": whole, "correlation": r, "spread": spread,
                    "volume": share}
    return found


def years(files):
    found = {}
    for name in [*EVERY, "calendar"]:
        for year in range(1992, 2014):
            lines = files.pair(name, year=year)
            if not lines:
                continue
            days, run, gauge = zip(*lines)
            sure = [line for line in lines if line[0] not in files.guessed]
            _, sure_run, sure_gauge = zip(*sure)
            old, new = middle(days, gauge), middle(days, run)
            four = "kge", "correlation", "spread", "volume"
            found[name, str(year)] = {
                "gauge_mm": math.fsum(gauge), "run_mm": math.fsum(run),
                "difference_pct": more(math.fsum(run), math.fsum(gauge)),
                "nse": nash(run, gauge), **dict(zip(four, gupta(run, gauge))),
                "measured_days": len(sure),
                "measured_nse": nash(sure_run, sure_gauge),
                **{f"measured_{part}": value for part, value in zip(
                    four, gupta(sure_run, sure_gauge))},
                "gauge_largest_day": days[gauge.index(max(gauge))],
                "gauge_largest_day_mm": max(gauge),
                "run_largest_day": days[run.index(max(run))],
                "run_largest_day_mm": max(run),
                "largest_difference_pct": more(max(run), max(gauge)),
                "gauge_half": old, "run_half": new,
                "half_later": (new - old).days}
    return found


def low_high(files):
    found = {}
    for years_, names in WITH.items():
        for name in names:
            _, run, gauge = zip(*files.pair(name, years_))
            low = percentile(gauge, 0.05), percentile(run, 0.05)
            high = upper(gauge), upper(run)
            found[name, years_] = {
                "gauge_low_day_mm": low[0], "run_low_day_mm": low[1],
                "low_difference_pct": more(low[1], low[0]),
                "gauge_high_mm": high[0], "run_high_mm": high[1],
                "high_difference_pct": more(high[1], high[0])}
    return found


def time(files):
    found = {}
    for years_, names in WITH.items():
        first, last = int(years_[:4]), int(years_[5:])
        for name in names:
            later = []
            for year in range(first, last + 1):
                days, run, gauge = zip(*files.pair(name, year=year))
                later.append((middle(days, run) - middle(days, gauge)).days)
            _, run, gauge = zip(*files.pair(name, years_))
            fits = {0: together(run, gauge)}
            for days in range(1, 61):
                fits[days] = together(run[days:], gauge[:-days])
                fits[-days] = together(run[:-days], gauge[days:])
            best = max(fits.values())
            found[name, years_] = {
                "mean_half_days_later": mean(later),
                "earliest_half": min(later), "latest_half": max(later),
                "late_by_days": next(days for days, value in fits.items()
                                     if value == best),
                "moved_correlation": best, "correlation": fits[0]}
    return found


def water(files):
    found = {}
    gauge = dict(files.gauge)
    for name in EVERY:
        parts = {column: files.of(name, column) for column in (
            "precipitation_mm", "evapotranspiration_mm", "storage_change_mm")}
        parts["flow_mm"] = files.flow[name]
        parts["gauge_mm"] = [(day, gauge[day]) for day, _ in files.flow[name]]
        sums = {}
        for column, lines in parts.items():
            for day, number in lines:
                year = sums.setdefault(str(year_of(day)), {})
                year.setdefault(column, []).append(number)
        sums = {year: {column: math.fsum(numbers) for column, numbers
                       in columns.items()} for year, columns in sums.items()}
        sums["mean"] = {column: mean(year[column] for year in sums.values())
                        for column in parts}
        for year, one in sums.items():
            rain = one["precipitation_mm"]
            found[name, year] = {
                **one, "rest_mm": rain - one["evapotranspiration_mm"]
                - one["flow_mm"] - one["storage_change_mm"],
                "left_by_the_gauge_mm": rain - one["gauge_mm"]}
    return found


def shading(files):
    found = {}
    for shaded, bare in BARE.items():
        both, span = [], years_of(shaded)
        chosen = range(int(span[:4]), int(span[5:]) + 1)
        for name in (shaded, bare):
            flow, snow, air = (
                [(day, mm) for day, mm in lines if year_of(day) in chosen]
                for lines in (files.flow[name], files.of(name, "snow_mm"),
                              files.of(name, "evapotranspiration_mm")))
            row = {str(year): math.fsum(mm for day, mm in flow
                                        if year_of(day) == year)
                   for year in chosen}
            row["year"] = mean(row.values())
            for number, month in enumerate(NAMES, 1):
                row[month] = math.fsum(mm for day, mm in flow
                                       if day.month == number) / len(chosen)
            row["Nov-Mar"] = math.fsum(row[month] for month in COLD)
            row["highest 1%"] = upper([mm for _, mm in flow])
            row["evaporates"] = math.fsum(mm for _, mm in air) / len(chosen)
            for month, last in (("May", (5, 31)), ("June", (6, 30))):
                row[f"snow at the end of {month}"] = mean(
                    mm for day, mm in snow if (day.month, day.day) == last)
            for year in (chosen[0], chosen[-1]):
                row[f"snow left {year}"] = dict(snow)[date(year, 9, 30)]
            both.append(row)
        for part, old in both[0].items():
            found[shaded, part] = {
                "with_mm": old, "without_mm": both[1][part],
                "difference_pct": more(both[1][part], old)}
    return found


def months(files, column):
    """{first day of a month: a column of the weather}."""
    return {date.fromisoformat(row["day"]): float(row[column])
            for row in rows_in(files.folder / "weather_months.csv")}


def rain_check(files):
    aorc = months(files, "aorc_basin_mm")
    found = {}
    for name in "ABF":
        rain = files.of(name, "precipitation_mm")
        for year in {year_of(day) for day, _ in rain}:
            run = math.fsum(mm for day, mm in rain if year_of(day) == year)
            read = math.fsum(mm for day, mm in aorc.items()
                             if year_of(day) == year)
            found[name, str(year)] = {"run_mm": run, "aorc_mm": read,
                                      "changed_pct": more(run, read)}
    return found


def rows_check(files, without="C", within="C_in_rows",
               years=range(1992, 2014)):
    found = {}
    for year in years:
        whole, rows = (math.fsum(mm for day, mm in files.flow[name]
                                 if year_of(day) == year)
                       for name in (without, within))
        found[str(year), ] = {"without_a_stop_mm": whole, "in_rows_mm": rows,
                              "changed_pct": more(rows, whole)}
    return found


def rows_of_a(files):
    return rows_check(files, "A_goes_on", "A", (2004, 2009))


def station_rain(files):
    found = {}
    for place in PLACES:
        rain = files.stations[f"{place}_precipitation_in"]
        read = {key: months(files, f"{key}_{place}_mm")
                for key in ("aorc", "pnnl")}
        for part in ("year", "Nov-Mar"):
            def chosen(day):
                return part == "year" or NAMES[day.month - 1] in COLD
            rows = {}
            for year in range(1992, 2014):
                days = [mm for day, mm in rain
                        if year_of(day) == year and chosen(day)]
                if None in days:
                    continue
                rows[str(year)] = {"measured": math.fsum(days), **{
                    key: math.fsum(mm for day, mm in table.items()
                                   if year_of(day) == year and chosen(day))
                    for key, table in read.items()}}
            rows["mean"] = {key: mean(row[key] for row in rows.values())
                            for key in ("measured", "aorc", "pnnl")}
            for year, row in rows.items():
                found[place, part, year] = {
                    "number": 1 if year != "mean" else len(rows) - 1,
                    "measured_mm": row["measured"],
                    "aorc_mm": row["aorc"], "pnnl_mm": row["pnnl"],
                    "aorc_difference_pct": more(row["aorc"], row["measured"]),
                    "pnnl_difference_pct": more(row["pnnl"],
                                                row["measured"])}
    return found


def station_gaps(files):
    found = {}
    for place in PLACES:
        for day, mm in files.stations[f"{place}_precipitation_in"]:
            if mm is None:
                row = found.setdefault((place, str(year_of(day))),
                                       {"missing_days": 0})
                row["missing_days"] += 1
    return found


def station_snow(files):
    """The station and the runs have the snow at the end of a day."""
    series = {"measured": dict(files.stations["trinity_snow_in"])}
    for name in "ACD":
        series[name] = {day: mm for day, mm in numbers(
            files.folder / "trinity_days.csv", f"{name}_snow_mm",
            (2010, 10, 1), (2013, 9, 30))}
    found = {}
    for year in (2011, 2012, 2013):
        for name, snow in series.items():
            days = [day for day in sorted(snow) if year_of(day) == year]
            top = max(days, key=lambda day: snow[day])      # the first one
            gone = next(day for day in days if day > top and snow[day] < 0.5)
            found[str(year), name] = {"largest_mm": snow[top],
                                      "largest_day": top, "gone_day": gone}
    return found


# {name of a table: what names a row, the function}
TABLES = {
    "volume": (("run", "years", "part"), volume),
    "fit": (("run", "years", "days"), fit),
    "years": (("run", "water_year"), years),
    "low_high": (("run", "years"), low_high),
    "time": (("run", "years"), time),
    "water": (("run", "water_year"), water),
    "shading": (("run", "part"), shading),
    "rain_check": (("run", "water_year"), rain_check),
    "rows_check": (("water_year",), rows_check),
    "rows_of_a": (("water_year",), rows_of_a)}
OF_THE_STATIONS = {
    "station_rain": (("station", "part", "water_year"), station_rain),
    "station_snow": (("water_year", "series"), station_snow),
    "station_gaps": (("station", "water_year"), station_gaps)}


# ----------------------------- the comparison --------------------------
def as_printed(value, words):
    """Whether a number or a word is the one that is printed."""
    if not isinstance(value, float) or math.isnan(value):
        return str(value) == words
    decimals = len(words.partition(".")[2])
    return abs(value - float(words)) <= 0.5 * 10 ** -decimals + 1e-7


def problems(folder):
    """What is wrong in the tables of a folder, and how many numbers were
    compared."""
    try:
        files = Files(folder)
        tables = {**TABLES, **(OF_THE_STATIONS if files.stations else {})}
        mine = {name: make(files) for name, (_, make) in tables.items()}
    except Wrong as problem:
        return [str(problem)], 0
    found, count = [], 0
    for name, (keys, _) in tables.items():
        printed = {tuple(row[key] for key in keys): row
                   for row in rows_in(files.folder / f"{name}.csv")}
        found += [f"{name}: the row {' '.join(key)} "
                  f"{'is missing' if key in mine[name] else 'has no reason'}"
                  for key in sorted(set(mine[name]) ^ set(printed))]
        for key in mine[name].keys() & printed.keys():
            row, right = printed[key], mine[name][key]
            if set(row) - set(keys) != set(right):
                found.append(f"{name}: the columns of {' '.join(key)}")
                continue
            for column, value in right.items():
                count += 1
                if not as_printed(value, row[column]):
                    found.append(f"{name}, {' '.join(key)}: {column} is "
                                 f"{row[column]}, not {value}")
    return found, count


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit(__doc__)
    wrong, compared = problems(sys.argv[1])
    for line in wrong:
        print("WRONG:", line)
    print(f"{compared:,} numbers compared, {len(wrong)} wrong")
    raise SystemExit(bool(wrong))
