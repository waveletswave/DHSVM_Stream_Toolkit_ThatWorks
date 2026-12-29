"""Three forests of the table for Annual NLCD have the season of the leaves
that was measured (issue #80). Their months are computed here from the data in
fixtures/leaf_area/, by the program of this file and by that of
scripts/acceptance/measured_leaf_area.py, which share no code: that one adds
up days, this one takes the area under the lines."""

import csv
import hashlib
import sys
from decimal import ROUND_HALF_UP, Decimal
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"
                       / "acceptance"))

import measured_leaf_area as script  # noqa: E402

from casewright.nlcd import LEAVES, SEASON, table  # noqa: E402

DATA = Path(__file__).parent / "fixtures" / "leaf_area"
DAYS = 31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31
FOREST = "deciduousForest"
LAYERS = 0.1, 0.3, 0.6


def rows_of(name):
    with open(DATA / name, newline="") as file:
        return list(csv.DictReader(file))


# ------------------ the months, once more from the data ----------------
def corners(site):
    """The leaf area of a site through the year as the corners of a line,
    (day of the year, leaf area). What was seen in ten days stands in their
    middle. Ten days before the first visit there is no leaf yet, and after
    the last one they fall by a quarter of the summer's area in ten days."""
    seen = [(int(row["first_day"]) + 4.5, int(row["days"]),
             float(row["plant_area"])) for row in rows_of("neon_ten_days.csv")
            if row["class"] == FOREST and row["site"] == site["site"]]
    if site["wood"]:
        wood = float(site["wood"])
    else:                       # what the site has before the leaves come
        bare = [area for day, _, area in seen if day < 100]
        wood = sum(bare) / len(bare)
    leaves = [(day, days, max(area - wood, 0)) for day, days, area in seen]
    summer = [(days, area) for day, days, area in leaves if 150 < day < 244]
    top = (sum(days * area for days, area in summer)
           / sum(days for days, _ in summer))
    line = [(day, area) for day, _, area in leaves]
    (first, _), (last, left) = line[0], line[-1]
    return [(first - 10, 0), *line, (last + 10 * left / (top / 4), 0)]


def mean_between(line, start, end):
    """The mean of what lies under the line between two times."""
    area = 0
    for (x0, y0), (x1, y1) in zip(line, line[1:]):
        a, b = max(x0, start), min(x1, end)
        if a < b:
            area += (b - a) * (y0 + (y1 - y0) * ((a + b) / 2 - x0)
                               / (x1 - x0))
    return area / (end - start)


def scaled(row):
    return [value / max(row) for value in row]


def shares():
    """Each month's share of the highest one: the mean of the sites."""
    ends = [0.5 + sum(DAYS[:month]) for month in range(13)]
    sites = [scaled([mean_between(corners(site), *month)
                     for month in zip(ends, ends[1:])])
             for site in rows_of("neon_sites.csv") if site["class"] == FOREST]
    assert len(sites) == 14
    return scaled([sum(month) / len(month) for month in zip(*sites)])


def tenths(value):
    """Rounded to a decimal, and a half upwards."""
    return float(Decimal(str(value)).quantize(Decimal("0.1"), ROUND_HALF_UP))


def test_deciduous_forest_has_the_measured_season():
    peak = max(LEAVES["Deciduous Broadleaf Forest"][0])
    assert peak == 4.7
    found = [tenths(round(peak * share, 6)) for share in shares()]
    assert found == [0.0, 0.0, 0.0, 1.0, 3.1, 4.7, 4.6, 4.5, 4.0, 2.5, 0.8,
                     0.1]
    assert SEASON["deciduous_forest"][0] == tuple(found)


def test_mixed_forest_is_the_mean_of_the_two_others():
    evergreen, = set(LEAVES["Evergreen Needleleaf Forest"][0])
    assert SEASON["mixed_forest"][0] == tuple(
        tenths(round((evergreen + leaves) / 2, 6))
        for leaves in SEASON["deciduous_forest"][0])


def test_woody_wetland_has_the_season_of_deciduous_forest():
    peak = max(LEAVES["Permanent wetlands"][0])
    leaves = SEASON["deciduous_forest"][0]
    assert SEASON["woody_wetland"][0] == tuple(
        tenths(round(peak * month / max(leaves), 6)) for month in leaves)


def test_the_other_program_finds_the_same():
    assert script.mean_share(FOREST) == pytest.approx(shares(), abs=1e-4)
    assert script.rows() == {name: numbers for name, (numbers, _)
                             in SEASON.items()}


def test_only_three_overstories_have_another_season():
    assert set(SEASON) == {"deciduous_forest", "mixed_forest",
                           "woody_wetland"}
    for name, layers in table(LAYERS).items():
        for layer, given in layers.items():
            source = given["lai"][1]
            assert ("NEON, Brown et al. (2025)" in source) == (
                name in SEASON and layer == "overstory"), (name, layer)


def test_the_stems_count_where_they_have_more():
    found = table(LAYERS)
    winter = 0, 1, 2, 11
    for name, row in (("deciduous_forest", "Deciduous Broadleaf Forest"),
                      ("mixed_forest", "Mixed Forests"),
                      ("woody_wetland", "Permanent wetlands")):
        lai, source = found[name]["overstory"]["lai"]
        leaves, stems = SEASON[name][0], LEAVES[row][1]
        assert lai == [max(pair) for pair in zip(leaves, stems)]
        if name != "mixed_forest":      # which has needles in every month
            assert {lai[month] for month in winter} == {stems[0]}
        assert f"SAI from {row!r} in WRF run/MPTABLE.TBL" in source


# -------------------------------- the data -----------------------------
def test_the_sites():
    """What the README says of the sites that were taken."""
    seen = {}
    for row in rows_of("neon_ten_days.csv"):
        assert int(row["first_day"]) % 10 == 1
        seen.setdefault((row["class"], row["site"]), []).append(
            (int(row["first_day"]), int(row["days"])))
    sites = {(row["class"], row["site"]): row
             for row in rows_of("neon_sites.csv")}
    assert set(seen) == set(sites)
    for place, row in sites.items():
        first, days = zip(*seen[place])
        assert list(first) == sorted(set(first)), place
        assert sum(days) == int(row["days"]), place
        assert int(row["plots"]) >= 4, place
        # from before the leaves come to the time when they fall
        assert first[0] <= 121 and first[-1] >= 281, place


def published(rows):
    """Rows in the form of the published table, with the columns that are
    read and one that is not."""
    return ["Network,Site,Latitude,NLCD,Plot,Date,PAI_up,WAI_up,Other",
            *(",".join(map(str, row)) + ",x" for row in rows)]


def test_the_means_of_ten_days_from_the_published_table():
    wood = "0.9+/-0.1"
    found = script.ten_days(published([
        # two plots on one day, and the same day of another year
        ("NEON", "AAAA", 40.0, FOREST, "AAAA_001", "02/05/2018", "2.0+/-0.1",
         wood),
        ("NEON", "AAAA", 41.0, FOREST, "AAAA_002", "02/05/2018", "4.0+/-0.1",
         wood),
        ("NEON", "AAAA", 40.0, FOREST, "AAAA_001", "02/05/2019", "5.0+/-0.1",
         wood),
        # the day of the year counts: 30 April is the 120th, and in a year
        # with a 29 February the 121st
        ("NEON", "AAAA", 40.0, FOREST, "AAAA_001", "30/04/2018", "1.0+/-0.1",
         wood),
        ("NEON", "AAAA", 40.0, FOREST, "AAAA_001", "30/04/2020", "7.0+/-0.1",
         wood),
        # nothing was measured
        ("NEON", "AAAA", 40.0, FOREST, "AAAA_001", "03/05/2018", "-999",
         wood),
        # another class at the same site, another site, another network
        ("NEON", "AAAA", 42.0, "mixedForest", "AAAA_003", "02/05/2018",
         "7.0+/-0.1", wood),
        ("NEON", "BBBB", 30.0, FOREST, "BBBB_001", "31/12/2020", "0.5+/-0.1",
         "-999"),
        ("ICOS", "AAAA", 50.0, FOREST, "AAAA_009", "02/05/2018", "9.0+/-0.1",
         wood)]))
    assert found == [
        # the mean of 3.0 (two plots), 5.0 and 7.0: a day has one vote
        (FOREST, "AAAA", 111, 1, 1.0), (FOREST, "AAAA", 121, 3, 5.0),
        (FOREST, "BBBB", 361, 1, 0.5), ("mixedForest", "AAAA", 121, 1, 7.0)]


def test_the_files_are_those_of_the_readme():
    text = (DATA / "README.md").read_text()
    files = sorted(DATA.glob("*.csv"))
    assert len(files) == 4
    for path in files:
        assert hashlib.sha256(path.read_bytes()).hexdigest() in text, path


def test_the_long_records():
    """The leaves of three forests that others measured with other
    instruments stay up as long as at the sites of NEON."""
    found = script.long_records()
    assert [row["place"] for row in found] == [
        "Harvard Forest", "Missouri Ozark", "Coweeta tower"]
    assert [row["years"] for row in found] == [21, 14, 5]
    leaves = np.array(LEAVES["Deciduous Broadleaf Forest"][0])
    for row in found:
        months = np.array(row["share"])
        assert months.max() == 1
        # August and September: as here, and not as in Noah-MP
        for month in (7, 8):
            assert abs(months[month] - shares()[month]) < 0.16
            assert months[month] - leaves[month] / 4.7 > 0.2
