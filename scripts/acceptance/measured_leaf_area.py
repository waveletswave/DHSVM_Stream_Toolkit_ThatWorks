"""The season of the leaves of three forests from measured leaf area (T14).

    python scripts/acceptance/measured_leaf_area.py [--write FOLDER]
        [--published all_fiducial_reference_measurements.csv]
        [--before REVISION]

The table for the classes of Annual NLCD (SEASON in src/forktail/nlcd.py)
has for deciduous forest, mixed forest and woody wetland the season that was
measured in deciduous forest. Here the months are computed from the data in
tests/fixtures/leaf_area/, whose README.md says where they come from. Neither
a network nor a model is needed. docs/audit/leaf_area_2026_12_29.md has the
results, and issue #80 the criteria.

The rule; the record says when each part of it was written down. The leaf area
of a month is the largest one of the year times the share of that month:

1. Plots of the National Ecological Observatory Network (NEON) that NLCD
   calls deciduous forest, photographed upwards (Brown et al. 2025). A site
   counts if it lies in the conterminous United States, has at least four such
   plots and was visited from spring to fall.
2. The plant area is given as the mean of every ten days of the year: of all
   years, one vote for a day. The area of the wood of the site is taken off.
   What is left are the leaves, and never less than 0.
3. A straight line leads from the middle of ten days to that of the next
   ones. Ten days before the first visit there are no leaves yet (this came
   with the program; 1 or 30 days give the same months); after the last one
   they go on falling, in ten days by a quarter of their mean area in summer.
   Issue #80 says a quarter of the peak. With that November would be 0.7 in
   deciduous forest and 0.5 in woody wetland, and not 0.8 and 0.6.
4. The mean of each month, divided by the highest month. Every site has one
   vote, and the mean of the sites is divided by its highest month again.

The largest leaf area is that of Noah-MP, 4.7 for deciduous forest and 3.5 for
woody wetland, which has the same season. Mixed forest is the mean of
deciduous and evergreen forest, as in Noah-MP. Deciduous forest is rounded
first, to a decimal and a half upwards, and the two others are computed from
its rounded months.

Tables:

- `season`: the shares at each site, their mean and standard deviation.
- `rows`: the leaves of the three classes, and what the table has with the
  stems, now and with Noah-MP's own months.
- `long_records`: the same shares at three forests that others measured for
  years with other instruments, against those of the 14 sites, and against
  what these give for the latitude of the place (a straight line for each
  month). No limit: one row for the whole country cannot fit every latitude.
- `other_forests`: plots of mixed forest and of woody wetland from the same
  data, with and without the wood, against the rows. No limit either. What the
  first and the last visit found is held to the ends of the year: no mixed
  forest was visited from November 7 to April 10.
- `changes`, with --before: every number and every source of the table that
  is not as in an earlier revision of this repository.

With --published the means of ten days are made again from the table that
Brown et al. published and compared with those of the fixtures.

Exit status 1 if the package has other months than these, if the published
table gives other means, or if something changed in the table that should not
have.
"""

import argparse
import csv
import subprocess
import sys
import types
from datetime import date, datetime
from pathlib import Path

import numpy as np
import pandas as pd

from forktail import nlcd

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "tests" / "fixtures" / "leaf_area"
DECIDUOUS, MIXED, WETLAND = "deciduousForest", "mixedForest", "woodyWetlands"
YEAR = np.arange(1, 366)
MONTH = np.array([date.fromordinal(day).month for day in range(1, 366)])
MONTHS = [f"{date(2001, month, 1):%b}" for month in range(1, 13)]
EVERGREEN = 4.0                 # the leaves of evergreen forest, all year
# Oishi et al. (2018), Agricultural and Forest Meteorology 252, 269-282,
# doi:10.1016/j.agrformet.2018.01.011, Table 4: the days of 2011 to 2015 on
# which the leaf area at the tower of Coweeta was at 25, 50 and 75% of its
# largest value, in spring, and at 75, 50 and 25% in autumn. They were read
# from the greenness that a camera on the tower saw.
COWEETA = {
    2011: ((110, 114, 117), (289, 298, 308)),
    2012: ((103, 108, 113), (288, 294, 300)),
    2013: ((119, 126, 133), (296, 303, 310)),
    2014: ((121, 125, 130), (296, 302, 309)),
    2015: ((114, 123, 131), (297, 301, 307))}


# ------------------------------ the data -------------------------------
def ten_days(lines):
    """From the published table, the mean plant area of every ten days of the
    year: (class, site, first day, days with a visit, mean). The mean of the
    plots of a day comes first, then that of the days."""
    seen = {}
    for row in csv.DictReader(lines):
        area = float(row["PAI_up"].split("+/-")[0])
        if row["Network"] != "NEON" or area == -999:
            continue
        day = datetime.strptime(row["Date"], "%d/%m/%Y")
        first = (day.timetuple().tm_yday - 1) // 10 * 10 + 1
        seen.setdefault((row["NLCD"], row["Site"], first), {}).setdefault(
            day, []).append(area)
    return [(*place, len(days), round(float(np.mean([
        np.mean(plots) for plots in days.values()])), 2))
        for place, days in sorted(seen.items())]


def read(name):
    return pd.read_csv(DATA / f"{name}.csv")


def visits(kind):
    """The sites of a class: {site: its row in neon_sites.csv and its rows in
    neon_ten_days.csv}."""
    seen = read("neon_ten_days")
    return {site["site"]: (site, seen[(seen["class"] == kind)
                                      & (seen["site"] == site["site"])])
            for _, site in read("neon_sites").iterrows()
            if site["class"] == kind}


# ------------------------------ the season -----------------------------
def by_month(course):
    """The mean of each month of a course through the year, day by day."""
    return np.array([course[MONTH == month].mean() for month in range(1, 13)])


def leaves(site, seen):
    """The leaf area over the plots of a site, day by day, and the area of
    the wood that was taken off."""
    middle, area = seen["first_day"] + 4.5, seen["plant_area"]
    wood = site["wood"]
    if np.isnan(wood):          # none is given: what the site has in winter
        wood = area[seen["first_day"] <= 91].mean()
    found = (area - wood).clip(lower=0)
    summer = middle.between(150, 244)
    top = np.average(found[summer], weights=seen["days"][summer])
    course = np.interp(YEAR, [middle.iloc[0] - 10, *middle], [0, *found])
    after = YEAR > middle.iloc[-1]
    course[after] = np.clip(found.iloc[-1] - top / 4 * (
        YEAR[after] - middle.iloc[-1]) / 10, 0, None)
    return course, wood


def shares(kind):
    """Of every site of a class what each month has of the highest one, with
    the leaf area of that month and the area of the wood."""
    found = {}
    for name, (site, seen) in visits(kind).items():
        course, wood = leaves(site, seen)
        months = by_month(course)
        found[name] = {
            "latitude": site["latitude"], "wood": round(wood, 2),
            "highest_month": months.max(),
            **dict(zip(MONTHS, months / months.max()))}
    return pd.DataFrame.from_dict(found, orient="index")


def mean_share(kind):
    mean = shares(kind)[MONTHS].mean().to_numpy()
    return mean / mean.max()


def tenths(values):
    """Rounded to a decimal, and a half upwards."""
    return np.floor(10 * np.round(values, 6) + 0.5) / 10


def rows():
    """The leaves of the three classes from January to December."""
    def peak(row):
        return max(nlcd.LEAVES[row][0])
    deciduous = tenths(peak("Deciduous Broadleaf Forest")
                       * mean_share(DECIDUOUS))
    found = {
        "deciduous_forest": deciduous,
        "mixed_forest": tenths((EVERGREEN + deciduous) / 2),
        "woody_wetland": tenths(peak("Permanent wetlands") * deciduous
                                / deciduous.max())}
    return {name: tuple(row.tolist()) for name, row in found.items()}


# ------------------------------ the checks -----------------------------
def seasons_of(record, wood):
    """The course of the leaves in every year of a long record, {year: [(day
    of the year, plant area)]}, whose visits begin by day 135, go on to day
    275 or longer and are at least ten. Before the leaves come and after they
    have fallen there are none."""
    found = {}
    for year, visited in record.items():
        day, area = map(np.array, zip(*sorted(visited)))
        if len(day) < 10 or day[0] > 135 or day[-1] < 275:
            continue
        found[year] = np.interp(
            YEAR, [1, min(day[0] - 1, 95), *day, max(day[-1] + 15, 325), 365],
            [0, 0, *(area - wood).clip(min=0), 0, 0])
    return found


def harvard_forest():
    """The plots without conifers; the wood is what they have before day
    110."""
    seen, record = read("harvard_forest"), {}
    for day, area in zip(pd.to_datetime(seen["date"]), seen["pai"]):
        record.setdefault(day.year, []).append((day.day_of_year, area))
    return seasons_of(record, before(record, 110))


def missouri_ozark():
    """The mean of the five lines around the tower, if three of them or more
    were measured; the wood is what they have before day 100."""
    seen, record = read("missouri_ozark"), {}
    for row in seen.replace(-9999, np.nan).to_dict("records"):
        areas = [value for name, value in row.items()
                 if name.startswith("LAI_") and not np.isnan(value)]
        if len(areas) >= 3:
            record.setdefault(int(row["Year"]), []).append(
                (int(row["DOY"]), np.mean(areas)))
    return seasons_of(record, before(record, 100))


def before(record, first):
    return np.mean([area for visited in record.values()
                    for day, area in visited if day < first])


def coweeta():
    """A line through the days of COWEETA. What it has below a quarter and
    above three quarters goes on as between these."""
    found = {}
    for year, ((a, b, c), (d, e, f)) in COWEETA.items():
        found[year] = np.interp(
            YEAR, [1, a - (b - a), a, b, c, c + (c - b),
                   d - (e - d), d, e, f, f + (f - e), 365],
            [0, 0, .25, .5, .75, 1, 1, .75, .5, .25, 0, 0])
    return found


def long_records():
    """The three long records, each with its share of every month, and what
    the sites of NEON have at its latitude."""
    sites = shares(DECIDUOUS)
    found = []
    for place, latitude, courses in (
            ("Harvard Forest", 42.5, harvard_forest()),
            ("Missouri Ozark", 38.7, missouri_ozark()),
            ("Coweeta tower", 35.1, coweeta())):
        months = by_month(np.mean(list(courses.values()), axis=0))
        fitted = np.array([np.polyval(np.polyfit(
            sites["latitude"], sites[month], 1), latitude)
            for month in MONTHS]).clip(min=0)
        found.append({"place": place, "latitude": latitude,
                      "years": len(courses), "share": months / months.max(),
                      "neon_at_its_latitude": fitted / fitted.max()})
    return found


def held(seen):
    """The plant area over plots, day by day, wood and all. Before the first
    visit and after the last one it stays as it was seen there."""
    return np.interp(YEAR, seen["first_day"] + 4.5, seen["plant_area"])


# ------------------------------ the tables -----------------------------
def line(first, values, digits=2):
    return {**first, **{month: round(float(value), digits)
                        for month, value in zip(MONTHS, values)}}


def season_rows():
    sites = shares(DECIDUOUS)
    found = [line({"site": name, **{
        key: round(row[key], 2) for key in (
            "latitude", "wood", "highest_month")}}, row[MONTHS])
        for name, row in sites.iterrows()]
    none = dict.fromkeys(("latitude", "wood", "highest_month"), "")
    return found + [
        line({"site": "mean, scaled to its highest month", **{
            key: round(sites[key].mean(), 2) for key in none}},
            mean_share(DECIDUOUS), 3),
        line({"site": "standard deviation", **{
            key: round(sites[key].std(), 2) for key in none}},
            sites[MONTHS].std()),
        line({"site": "Noah-MP, leaves", **none}, np.array(nlcd.LEAVES[
            "Deciduous Broadleaf Forest"][0]) / 4.7)]


def row_rows():
    """The rows computed here, those of the package, and what the table had
    with the months of Noah-MP."""
    found, table = [], nlcd.table((1.0,))
    for name, numbers in rows().items():
        own = nlcd.LEAVES[nlcd.COVERS[name].leaves]
        found += [line({"class": name, "what": what}, values, 1)
                  for what, values in (
            ("leaves, from the data", numbers),
            ("leaves, in the package", nlcd.SEASON[name][0]),
            ("leaves, Noah-MP", own[0]), ("stems, Noah-MP", own[1]),
            ("in the table", table[name]["overstory"]["lai"][0]),
            ("in the table with Noah-MP's months", map(max, zip(*own))))]
    return found


def record_rows():
    mean = mean_share(DECIDUOUS)
    found = []
    for record in long_records():
        first = {"place": record["place"], "latitude": record["latitude"],
                 "years": record["years"]}
        share = record["share"]
        found += [line({**first, "what": what}, values) for what, values in (
            ("share", share), ("minus the mean of the 14 sites",
                               share - mean),
            ("minus the 14 sites at its latitude",
             share - record["neon_at_its_latitude"]))]
    return found


def other_rows():
    """Mixed forest and woody wetland: the plant area and the leaves of every
    site as shares of the highest month, with their mean, and the rows of the
    package in the same form."""
    found = []
    for kind, name in ((MIXED, "mixed_forest"), (WETLAND, "woody_wetland")):
        sites = visits(kind)
        for what in ("with the wood", "without the wood"):
            of_sites = []
            for site, (given, seen) in sites.items():
                months = by_month((held(seen) - (
                    given["wood"] if what == "without the wood" else 0)
                    ).clip(min=0))
                of_sites.append(months / months.max())
                found.append(line({
                    "class": name, "what": what, "place": site,
                    "latitude": given["latitude"],
                    "highest_month": round(months.max(), 2)}, of_sites[-1]))
            mean = np.mean(of_sites, axis=0)
            found.append(line({"class": name, "what": what, "place": "mean",
                               "latitude": "", "highest_month": ""},
                              mean / mean.max()))
        own = nlcd.LEAVES[nlcd.COVERS[name].leaves]
        for what, numbers in (("in the table", nlcd.table((1.0,))[name][
                "overstory"]["lai"][0]), ("in the table with Noah-MP's months",
                                          list(map(max, zip(*own))))):
            found.append(line({"class": name, "what": what, "place": "",
                               "latitude": "", "highest_month": max(numbers)},
                              np.array(numbers) / max(numbers)))
    return found


def change_rows(revision):
    """What the table has for every class that it did not have in an earlier
    revision."""
    def git(*arguments):
        return subprocess.run(["git", *arguments], cwd=ROOT, check=True,
                              capture_output=True, text=True).stdout
    # the package and its folder were called casewright until January 1, 2027
    path = next(name for name in git(
        "ls-tree", "-r", "--name-only", revision, "src").split()
        if name.endswith("/nlcd.py"))
    source = git("show", f"{revision}:{path}").replace("casewright",
                                                       "forktail")
    earlier = types.ModuleType("nlcd_before")
    sys.modules["nlcd_before"] = earlier        # dataclasses look there
    exec(compile(source, f"nlcd.py at {revision}", "exec"), earlier.__dict__)
    found = []
    for layers in ((0.1, 0.3, 0.6), (0.06, 0.13, 0.21), (0.2, 0.6, 1.1)):
        was, now = earlier.table(layers), nlcd.table(layers)
        if {name: list(canopy) for name, canopy in was.items()} != {
                name: list(canopy) for name, canopy in now.items()}:
            raise SystemExit("the classes have other canopy layers")
        found += [{
            "class": name, "canopy_layer": layer, "value": value,
            **{f"numbers_{when}": " ".join(map(str, np.atleast_1d(
                given[name][layer][value][0]))) for when, given
               in (("before", was), ("now", now))},
            **{f"source_{when}": given[name][layer][value][1]
               for when, given in (("before", was), ("now", now))}}
            for name, canopy in now.items() for layer, values
            in canopy.items() for value in {**values, **was[name][layer]}
            if values.get(value) != was[name][layer].get(value)]
    return [dict(row) for row in dict.fromkeys(
        tuple(row.items()) for row in found)]


def published_rows(path):
    """The means of ten days from the published table against those of the
    fixtures."""
    with open(path, newline="", encoding="utf-8") as file:
        given = {row[:3]: row[3:] for row in ten_days(file)}
    return [{"class": row["class"], "site": row["site"],
             "first_day": row["first_day"], "days": row["days"],
             "plant_area": row["plant_area"],
             **dict(zip(("published_days", "published_plant_area"), given.get(
                 (row["class"], row["site"], row["first_day"]), ("", ""))))}
            for row in read("neon_ten_days").to_dict("records")]


# ------------------------------ the script -----------------------------
def failures(tables):
    failed = [f"{name}: the data give {numbers}, the package has "
              f"{nlcd.SEASON[name][0]}" for name, numbers in rows().items()
              if numbers != nlcd.SEASON[name][0]]
    failed += [f"{row['class']}, {row['site']}, day {row['first_day']}: "
               f"{row['plant_area']} on {row['days']} days, not "
               f"{row['published_plant_area']} on {row['published_days']}"
               for row in tables.get("published", ())
               if row["days"] != row["published_days"] or abs(
                   row["plant_area"] - row["published_plant_area"]) > 0.0101]
    if "changes" in tables:
        changed = {(row["class"], row["canopy_layer"], row["value"])
                   for row in tables["changes"]}
        leaf_area, albedo = ({(name, "overstory", value) for name
                              in nlcd.SEASON} for value in ("lai", "albedo"))
        failed += [f"{' '.join(place)} is not as before" for place
                   in sorted(changed - leaf_area - albedo)]
        failed += [f"{' '.join(place)} is as before" for place
                   in sorted(leaf_area - changed)]
        failed += [f"{row['class']} albedo has another source" for row
                   in tables["changes"] if row["value"] == "albedo"
                   and row["source_before"] != row["source_now"]]
    return failed


def main():
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--write", type=Path, metavar="FOLDER")
    parser.add_argument("--published", type=Path, metavar="FILE")
    parser.add_argument("--before", metavar="REVISION")
    args = parser.parse_args()

    tables = {"season": season_rows(), "rows": row_rows(),
              "long_records": record_rows(), "other_forests": other_rows()}
    if args.before:
        tables["changes"] = change_rows(args.before)
    for name, found in tables.items():
        print(f"\n{name}\n" + pd.DataFrame(found).to_string(index=False))
        if args.write:
            args.write.mkdir(parents=True, exist_ok=True)
            pd.DataFrame(found).to_csv(args.write / f"{name}.csv",
                                       index=False)
    if args.published:
        tables["published"] = published_rows(args.published)
        print(f"\n{len(tables['published'])} means of ten days compared with "
              f"{args.published.name}")
    failed = failures(tables)
    print("\n" + ("\n".join(failed) or "all criteria are met"))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
