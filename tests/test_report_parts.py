"""The parts of the report on cases that the small one of
test_report_whole.py is not: more than one outlet or class, water that stays,
a run that lacks something, weather of a grid or of years. Each test changes
what was gathered of the small case and reads the part again."""

import copy
import html
import os
import re
import shlex
import shutil
import subprocess
from dataclasses import replace
from datetime import datetime, timedelta, timezone
from pathlib import Path, PurePath

import numpy as np
import pandas as pd
import pytest
import rasterio
import yaml
from rasterio.crs import CRS
from report_case import HOUR, WAVE, build, run_dhsvm, run_ef5
from test_dhsvm_input import DHSVM
from test_ef5 import GOOD_LOG
from test_ef5_input import SNOWY
from test_report_wader import CLOCK, FLATS
from test_report_whole import Page

from forktail import nldas2
from forktail.checksums import AsBuilt
from forktail.config import Expected, GivenStates, OtherFlow, Point
from forktail.report import figures, land, origin, outcome, whole
from forktail.report.checks import FAILED, OPEN, PASSED, Check, checks
from forktail.report.flow import Pair, Series
from forktail.report.look import Compared, Place, _with_others, look
from forktail.report.page import NOTHING, Paths
from forktail.report.storage import Rounding
from forktail.report.wader import KNOWN_AT, RULES, Answer, Rule
from forktail.standard_case import checksum

WEST = timedelta(hours=-5)


@pytest.fixture(scope="module")
def seen(tmp_path_factory):
    folder = tmp_path_factory.mktemp("camp_branch")
    out, path = build(folder)
    run_dhsvm(out / "dhsvm")
    run_ef5(out / "ef5")
    return look(path)


@pytest.fixture
def found(seen):
    """What there is of the small case, for a test to change."""
    return copy.deepcopy(seen)


def read(made):
    """A part as a reader sees it: its text, and its tables by their ids."""
    page = Page('<h2 id="it"></h2>' + "".join(made))
    return page.text("it"), page.tables


def pictures(made):
    return "".join(made).count("<figure")


# ------------------------------- the basin -----------------------------
def test_the_largest_outlet_comes_first(found):
    network = found.case.network
    small = network.outlets.assign(reach_id=2, drainage_area=5e5)
    found.case.network = replace(network, outlets=pd.concat(
        [small, network.outlets], ignore_index=True))
    text, tables = read(land.basin(found))
    assert [row[-1] for row in tables["outlets"][1:]] == ["3.390", "0.500"]
    assert "no other place where water leaves" not in text


@pytest.mark.parametrize("lower, said", [
    ([0.004], None),            # as good as level with it
    ([0.004, 0.006], "1 cell of the basin lies lower than the outlet, by up "
     "to 0.01 m."),
    ([0.5, 2.0, 0.25], "3 cells of the basin lie lower than the outlet, by "
     "up to 2.00 m.")])
def test_a_hollow_below_the_outlet(found, lower, said):
    """The build fills it, so the first page says that the outlet is the
    lowest place. In the elevation of the case it is not."""
    network = found.case.network
    level, = network.outlets.elevation
    more = network.outlets.assign(reach_id=2, drainage_area=5e5,
                                  elevation=level + 3)
    found.case.network = replace(network, outlets=pd.concat(
        [more, network.outlets], ignore_index=True))
    height = found.case.fields["elevation"].values
    inside = np.argwhere(found.case.fields["basin_mask"].values == 1)
    assert height[tuple(inside.T)].min() == level
    for place, less in zip(inside[100:], lower):
        height[tuple(place)] = level - less
    text = read(land.basin(found))[0]
    if said is None:
        assert "lower than the outlet" not in text
    else:
        assert f"{said} They are in hollows of the elevation map, which the " \
            "build fills for the flow directions and for the height of the " \
            "outlet on the first page." in text
    # with a lower outlet the first page has a height, and these can be on
    # the way there
    found.manifest["checks"]["basin.outlets"]["found"][
        "above_the_lowest_place"] = 1.5
    assert "lower than the outlet" not in read(land.basin(found))[0]
    # and older cases do not say whether it is the lowest place
    del found.manifest["checks"]["basin.outlets"]
    assert "lower than the outlet" not in read(land.basin(found))[0]


def test_a_basin_at_the_edge_of_the_map(found):
    said = "The basin touches the edge of the elevation map"
    assert said not in read(land.basin(found))[0]
    found.manifest["checks"]["basin.outline"]["found"][
        "touches_the_edge_of_the_dem"] = True
    more = "There its border is that edge and not a divide, so a part of " \
        "the basin may be missing. How much that is, the map cannot tell."
    assert f"{said}. {more}" in read(land.basin(found))[0]
    # the map ends beside one cell
    rows, cols = np.nonzero(found.case.fields["basin_mask"].values == 1)
    west = np.argmin(cols)
    found.case.fields["elevation"].values[:, :cols[west]] = np.nan
    number = (cols == cols[west]).sum()
    assert f"{said} with {number} cell{'s' if number > 1 else ''}: " \
        f"{number} in the west. {more}" in read(land.basin(found))[0]


def test_where_the_water_stays(found):
    """The largest places first, and those of a size from west to east."""
    places = [{"x": 100.0 * (n % 7), "y": float(n), "cells": 5 if n < 12
               else n, "cells_in_the_loop": 2} for n in range(14)]
    found.manifest["checks"]["dhsvm.stranded_water"]["found"] = {
        "stranded_cells": 85, "basin_cells": 4276,
        "stranded_share": 85 / 4276, "places": places}
    text, tables = read(land.basin(found))
    rows = [(int(row[2]), float(row[0]), float(row[1]))
            for row in tables["stranded"][1:]]
    assert rows == sorted(
        ((p["cells"], p["x"], p["y"]) for p in places),
        key=lambda row: (-row[0], *row[1:]))[:12]
    assert [row[0] for row in rows[:3]] == [13, 12, 5]
    assert "From 85 of 4,276 cells, 1.99% of the basin, it leads to no " \
        "channel" in text
    assert "the 12 largest of 14 places" in text
    assert "It gives no reason" in text
    found.config = replace(found.config, report=replace(
        found.config.report, expected=(
            Expected(FLATS, 0, 2, "flat land", "water stays"),)))
    assert "The reason that it gives: flat land." in \
        read(land.basin(found))[0]


# ------------------------------ the channels ---------------------------
def test_every_reach_is_in_one_class(found):
    network = found.case.network
    area = network.reaches.drainage_area.to_numpy().copy()
    area[:2] = 1e5, 1e6             # the ends of the classes
    found.case.network = replace(network, reaches=network.reaches.assign(
        drainage_area=area))
    rows = read(land.network(found))[1]["reaches"][1:]
    assert sum(int(row[1]) for row in rows) == len(area)
    assert int(rows[1][1]) == ((area >= 1e5) & (area < 1e6)).sum()


def test_channels_that_do_not_descend(found):
    network, least = found.case.network, found.config.channels.min_slope
    slope = network.reaches.slope.to_numpy().copy()
    slope[slope <= least] = 2 * least
    said = "do not descend on the elevation map"

    def text():
        found.case.network = replace(network, reaches=network.reaches.assign(
            slope=slope))
        return read(land.network(found))[0]
    assert said not in text()
    slope[:2] = least
    assert f"2 reaches {said} and got the smallest slope" in text()


def test_how_far_the_curves_hold():
    region = "appalachian_highlands"
    low, high = land.REGIONS[region].areas
    inside = [low, (low + high) / 2, high]
    for more, said in (
            ([], ", as all of the reaches here do."),
            ([low / 2], ". 1 of the 4 reaches here, 25%, drain less; their "
             "size goes beyond the data."),
            ([2 * high, 3 * high], ". 2 of the 5 reaches here, 40%, drain "
             "more; their size goes beyond the data."),
            ([low / 2, 2 * high], ". 1 of the 5 reaches here, 20%, drain "
             "less and 1, 20%, drain more; their size goes beyond the "
             "data.")):
        text = land._region(region, pd.Series([*inside, *more]))
        assert text.endswith(f"{high:,.0f} km\N{SUPERSCRIPT TWO}{said}")
    assert land._region("", pd.Series(inside)).startswith("The user gave")


def test_the_reaches_as_dhsvm_reads_them(found):
    """In classes, whose widths are not those of the reaches (N6 of the
    second review)."""
    reaches = found.case.network.reaches
    folder = found.folder / "dhsvm" / "input"
    classes = {row[0]: float(row[1]) for row in map(str.split, (
        folder / "stream.class.dat").read_text().splitlines()[1:])}
    ratios = [classes[row[4]] / width for row, width in zip(map(
        str.split, (folder / "stream.network.dat").read_text().splitlines()),
        reaches.width)]
    said = (f"DHSVM reads the reaches in {len(classes)} classes. The bank "
            "height of a class is at most 0.5 cm from that of its reaches. "
            "Its width is the mean of theirs, "
            f"{100 * min(ratios) - 100:.1f} to +{100 * max(ratios) - 100:.1f}"
            "% from that of one of them, and DHSVM does not use it")
    assert said in read(land.network(found))[0]
    assert "The bank height is another number: from it, the slope and " \
        "Manning's n" in read(land.network(found))[0]
    # the class of a reach can have the lower bank of the two
    found.case.network = replace(found.case.network, reaches=reaches.assign(
        bank_height=reaches.bank_height + 0.1))
    apart = float(re.search(r"is at most ([\d.]+) cm from that of its reaches",
                            read(land.network(found))[0])[1])
    assert 10 <= apart <= 10.5
    # without DHSVM, or with files that somebody has broken
    found.entries = []
    assert "DHSVM reads the reaches in" not in read(land.network(found))[0]


# ---------------------------- soil and plants --------------------------
def classed(found, name, share=0.25):
    """Give the basin three classes of soil or of vegetation, of which the
    second has most cells and the third none."""
    part = getattr(found.case, name)
    item, = part.classes
    field = found.case.fields[f"{name}_class"]
    values = np.full_like(field.values, 2)
    values[:, :int(values.shape[1] * share)] = 1
    found.case.fields[f"{name}_class"] = replace(field, values=values)
    setattr(found.case, name, replace(part, classes=tuple(
        replace(item, name=f"{name}_{n}") for n in (1, 2, 3))))
    inside = found.case.fields["basin_mask"].values == 1
    return [int(((values == n) & inside).sum()) for n in (1, 2)]


@pytest.mark.parametrize("name", ["soil", "vegetation"])
def test_the_classes_of_the_basin(found, name):
    """Those that are there, the largest first, with a map of each."""
    before = pictures(land.ground(found))
    first, second = classed(found, name)
    assert 0 < first < second
    made = list(land.ground(found))
    rows = read(made)[1][f"{name}_classes"][1:]
    assert [row[:3] for row in rows] == [
        [f"{name}_{n}", f"{cells:,}", f"{100 * cells / 4276:.1f}"]
        for n, cells in ((2, second), (1, first))]
    assert pictures(made) == before + 1
    # the numbers of all three are in the part on the parameters
    text, tables = read(origin.parameters(found))
    assert {f"{name}_{n}" for n in (1, 2, 3)} <= tables.keys()
    assert text.count("is not in the basin, and the models get it all the "
                      "same") == (1 if name == "soil" else 0)


def test_cells_that_had_no_class(found):
    said = "of the basin had no class there and took that of the nearest"
    assert said not in read(land.ground(found))[0]
    found.case.soil = replace(found.case.soil, filled=(9, 3))
    found.case.vegetation = replace(found.case.vegetation, filled=(9, 4))
    text = read(land.ground(found))[0]
    assert f"3 cells {said}" in text and f"4 cells {said}" in text


def test_where_the_numbers_of_a_class_come_from(found):
    item, = found.case.soil.classes
    default, user = "Table 1, not calibrated", "configuration"

    def said(*texts):
        return land._origin(replace(item, sources=dict(enumerate(texts))))
    assert said(default, default) == "defaults of Forktail, not calibrated"
    assert said(user, user) == "the user gave them"
    assert said(user, default, user) == (
        "1 of 3 are defaults of Forktail, not calibrated; the user gave "
        "the others")
    # the user may name where they have them from
    assert said("a pit", "a pit") == "the user took them from a pit"
    assert said("a pit", default, user, "a book") == (
        "1 of 4 are defaults of Forktail, not calibrated; the user took "
        "the others from a pit; a book")
    assert said("a", "b", "c") == "the user took them from a; b; c"
    assert said("a", "b", "c", "d") == (
        "the user took them from 4 sources: part 9")
    assert said("burn class high: configuration", user) == (
        "the user took them from burn class high")


def test_what_grows_in_a_class(found):
    """The name of a class can say nothing to a reader: its heights do."""
    item, = found.case.vegetation.classes
    over = {**item.values["overstory"], "height": 2.5, "cover": 0.155}
    under = {**item.values["understory"], "height": 0.5}

    def said(**values):
        found.case.vegetation = replace(found.case.vegetation, classes=[
            replace(item, canopy=tuple(values), values=values)])
        return read(land.ground(found))[1]["vegetation_classes"]
    head, row = said(overstory=over, understory=under)
    assert head[3] == "What grows there"
    assert row[3] == "overstory of 2.5 m over 15.5% of a cell, understory " \
        "of 0.5 m"
    assert said(understory=under)[1][3] == "understory of 0.5 m"
    assert said()[1][3] == "bare ground"


def test_the_source_of_a_class_has_no_folder(found):
    where, short = "/home/me/pit.csv", "\N{HORIZONTAL ELLIPSIS}/pit.csv"
    for name in ("soil", "vegetation"):
        part = getattr(found.case, name)
        setattr(found.case, name, replace(part, classes=[replace(
            item, sources=dict.fromkeys(item.sources, where)
            if name == "soil" else {layer: dict.fromkeys(own, where)
                                    for layer, own in item.sources.items()})
            for item in part.classes]))
    tables = read(land.ground(found))[1]
    for name in ("soil", "vegetation"):
        for row in tables[f"{name}_classes"][1:]:
            assert row[-1] == f"the user took them from {short}"


def test_the_depth_of_the_soil(found):
    """One number has no map. What was not measured is called so."""
    soil, field = found.case.soil, found.case.fields["soil_depth"]
    before = pictures(land.ground(found))
    assert "Nobody measured the depth of the soil." in \
        read(land.ground(found))[0]
    found.case.soil = replace(soil, depth=replace(
        soil.depth, map="file", filled=(5, 2)))
    text = read(land.ground(found))[0]
    assert "The depth of the soil comes from " in text
    assert "2 cells of the basin had no depth there" in text
    found.case.soil = replace(soil, depth=replace(soil.depth, map="uniform"))
    found.case.fields["soil_depth"] = replace(
        field, values=np.full_like(field.values, 1.5))
    made = list(land.ground(found))
    assert "The depth of the soil is 1.5 m in every cell" in read(made)[0]
    assert pictures(made) == before - 1


# -------------------------------- weather ------------------------------
def test_the_months_of_more_than_a_year(found):
    """Each has its own line and column: May of the next year is another
    month."""
    forcing, days = found.case.forcing, 400
    values = {name: np.ones((days, *item.shape[1:]), "float32")
              for name, item in forcing.values.items()}
    found.case.forcing = replace(
        forcing, start=datetime(2016, 5, 1, 5, tzinfo=timezone.utc),
        step=timedelta(days=1), values=values)
    rows = read(land.ground(found))[1]["months"][1:]
    months = pd.date_range("2016-05-01", periods=14, freq="MS")
    assert [row[0] for row in rows] == [
        *(f"{month:%Y-%m}" for month in months), "All"]
    lengths = [month.days_in_month for month in months[:-1]]
    assert [float(row[1]) for row in rows] == [
        *lengths, days - sum(lengths), days]
    assert {row[2] for row in rows} == {"1.0"}


def test_the_mean_temperature_is_that_of_all_steps(found):
    """And not that of the months, which have 5 and 19 steps here."""
    heat = np.zeros_like(found.case.forcing.values["air_temperature"])
    heat[:5] = 12
    found.case.forcing.values["air_temperature"] = heat
    rows = read(land.ground(found))[1]["months"][1:]
    assert [row[2] for row in rows] == ["12.0", "0.0", "2.5"]


def test_the_weather_of_a_grid(found):
    """Only the cells that serve the basin are in the table."""
    case, forcing = found.case, found.case.forcing
    points = forcing.points(case.grid.crs)
    values = {name: np.stack([np.full(len(item), np.nan), item[:, 0]],
                             axis=1)[:, None]
              for name, item in forcing.values.items()}
    case.forcing = replace(
        forcing, form="grid", crs=case.grid.crs, names=(), values=values,
        x=np.array([points.x[0] - 5000, points.x[0]]), y=points.y[:1],
        elevation=np.array([[1.0, 700.0]]), needed=np.array([[False, True]]))
    text, tables = read(land.ground(found))
    (name, x, _, height, rain, _), = tables["weather"][1:]
    assert (name, height) == ("cell_0_1", "700.0")
    assert float(x.replace(",", "")) == pytest.approx(points.x[0], abs=0.1)
    assert float(rain) == pytest.approx(
        forcing.values["precipitation"][:, 0].sum(dtype="float64"), abs=0.05)
    assert "The weather comes from 1 cell of the grid of" in text
    assert "Whether a station stood there" not in text
    # a year of NLDAS-2 is weather, and the map of its heights is none
    for name, title in (("nldas2_2016", "NLDAS-2 (NASA): the weather of 2016"),
                        ("nldas2_heights", nldas2.GROUND)):
        found.manifest["sources"][name] = {"title": title}
    case.forcing = replace(case.forcing, sources=(
        "nldas2_2016", "nldas2_heights"))
    text, _ = read(land.ground(found))
    assert ("1 cell of the grid of NLDAS-2 (NASA): the weather of 2016, with "
            "a record for every hour") in text


def test_the_months_of_prism(found):
    """The reader sees both sums of every month, and what the one number was;
    PRISM is not named as the source of the hours."""
    case, forcing = found.case, found.case.forcing
    points = forcing.points(case.grid.crs)
    case.forcing = replace(
        forcing, form="grid", crs=case.grid.crs, names=(),
        sources=(*forcing.sources, "prism_2016"), values={
            name: item[:, :, None] for name, item in forcing.values.items()},
        x=points.x[:1], y=points.y[:1], elevation=np.array([[700.0]]),
        needed=np.array([[True]]))
    found.manifest["sources"]["prism_2016"] = {
        "title": "PRISM: the precipitation of the months of 2016"}
    plain_, tables = read(land.ground(found))
    assert "PRISM" not in plain_ and "prism" not in tables
    case.forcing.record["monthly_precipitation"] = {
        "months": {
            "2016-05": {"source_mm": 80.04, "prism_mm": 120.0,
                        "case_mm": 119.5, "times": [1.2, 10.0]},
            "2016-06": {"source_mm": 0.0, "prism_mm": 3.0, "case_mm": 0.0,
                        "times": None}},
        "left_as_they_are": {}, "hours_that_the_source_lacks": {}}
    text, tables = read(land.ground(found))
    title, = {found.manifest["sources"][name]["title"]
              for name in forcing.sources}
    assert f"1 cell of the grid of {title}, with a record" in text
    assert tables["prism"] == [
        ["Month", "Source, mm", "PRISM, mm", "This case, mm",
         "Smallest factor", "Largest factor"],
        ["2016-05", "80.0", "120.0", "119.5", "1.20", "10.00"],
        ["2016-06", "0.0", "3.0", "0.0", "", ""],
        ["All", "80.0", "123.0", "119.5", "", ""]]
    assert "brought to the monthly sums of PRISM " \
        "(forcing.monthly_precipitation)" in text
    assert "cannot say which of the two amounts is closer to the truth" in text


def test_the_places_of_the_weather_and_the_wind(found):
    """A file does not say whether a station stood there, and DHSVM takes
    the wind for that of another height."""
    text = read(land.ground(found))[0]
    assert "The weather comes from 1 place, in one file, with a record for " \
        "every hour. Whether a station stood there, as DHSVM calls each of " \
        "them, or the numbers are those of a grid, the files do not say. " \
        "Part 8 has what the configuration says of their source." in text
    said = "It takes the wind for that 36 m above the ground, its Reference " \
        "Height. "
    assert f"{said}It was measured 10 m above the ground " \
        "(forcing.wind_height_m), and nothing converts it." in text
    settings = found.case.forcing.settings
    settings["wind_height_m"] = None
    assert f"{said}At which height the wind was measured nobody said " \
        "(forcing.wind_height_m)." in read(land.ground(found))[0]
    settings["wind_height_m"] = 36
    assert f"{said}That is where it was measured" in \
        read(land.ground(found))[0]
    found.entries, found.runs = [], {"ef5": found.runs["ef5"]}
    assert "Reference Height" not in read(land.ground(found))[0]


@pytest.mark.parametrize("given, said", [
    ("vegetation: {map: file, date: 2016-05-01}",
     "The map holds for 2016-11-24. The vegetation stays the same in the "
     "whole run."),
    ("vegetation: {map: nlcd, year: 2016}", "The map holds for 2016-11-24."),
    ("vegetation: {map: file}",
     "For which year it holds nobody said. In the place of a date the case "
     "has the first day of the period, 2016-11-24, and that says nothing of "
     "its age. The vegetation stays the same in the whole run."),
    ("vegetation: {map: uniform}",
     "The user gave one class for the whole basin. For which year it holds "
     "nobody said"),
    ("vegetation: {map: uniform, date: 2016-11-24}",
     "The user gave one class for the whole basin. It stands for "
     "2016-11-24.")])
def test_for_which_year_the_vegetation_holds(found, given, said):
    """The start of the period is not a year that somebody has given."""
    found.read = given
    kind = yaml.safe_load(given)["vegetation"]["map"]
    found.config = replace(found.config, vegetation=replace(
        found.config.vegetation, map=kind))
    assert said in read(land.ground(found))[0]


def test_what_is_odd_about_the_weather(found):
    record = found.case.forcing.record
    record["above_the_sky"] = {"a": 0.001, "b": 0.031, "c": None}
    record["set_to_the_limit"] = {"a": {"relative_humidity": 2},
                                  "b": {"relative_humidity": 1}}
    record["filled"] = {"a": {"wind_speed": 1}}
    record["unlikely"] = {"wind_speed": ["a", "b"]}
    text = read(land.ground(found))[0]
    assert "The sunlight does not fit the sun: at the worst place 3.10% of " \
        "the records with sunlight are more than reaches the top of the " \
        "atmosphere at that time, and 2% are allowed." in text
    assert "set to the limit of it: 3 records of the relative humidity, at " \
        "2 places." in text
    assert "because it was missing: 1 record of the wind speed, at 1 place." \
        in text
    assert "The mean of the wind speed is unlikely at 2 places: a, b." in text
    # that was accepted, and somebody may say why
    accepted = "The configuration lets the build go on with it " \
        "(forcing.on_clock_problem). "
    assert accepted + "It gives no reason (report.expected_findings, for " \
        "the rule DHSVM-CFG-001 of wader)." in text
    found.config = replace(found.config, report=replace(
        found.config.report, expected=(
            Expected(FLATS, 0, 2, "flat land", "water stays"),
            Expected(CLOCK, 1, 0, "as in /home/me/old.yaml.", "late"))))
    text = read(land.ground(found))[0]
    said = accepted + "The reason that it gives: as in " \
        "\N{HORIZONTAL ELLIPSIS}/old.yaml."
    assert said in text and said + "." not in text
    record["above_the_sky"] = {"a": 0.02, "b": 0.0}         # what is allowed
    text = read(land.ground(found))[0]
    assert "The sunlight fits the sun: at most 2.00% of the records with " \
        "sunlight at a place are more than" in text
    assert "on_clock_problem" not in text


# --------------------------------- wader -------------------------------
def answered(found, *rules, expected=()):
    """The part on wader, where its answer has these rules, and all others
    are in order."""
    names = {rule.id for rule in rules}
    found.answer = Answer("0.1.0", Path("INPUT"), {}, (*rules, *(
        Rule(name, "a title", "pass", "a summary", ()) for name in RULES
        if name not in names)), 0.0)
    found.config = replace(found.config, report=replace(
        found.config.report, expected=tuple(expected)))
    return read(outcome.wader(found))


def test_an_answer_about_another_input(found):
    found.no_answer = "wader was asked about another folder"
    text, tables = answered(found)
    assert "This answer is not about the input that is there now: wader was " \
        "asked about another folder." in text
    assert "wader 0.1.0 looked at 40 rules." in text and "rules" in tables
    found.no_answer = None
    assert "This answer is not" not in read(outcome.wader(found))[0]


def test_what_wader_saw_is_printed_without_its_folders(found):
    """The answer is a text of another program (P5 of the third review)."""
    assert "wader 0.1.0 looked at 40 rules." in answered(found)[0]
    found.answer = replace(found.answer, context={
        "grid": "76 rows x 84 columns",
        "input": "/home/anna/my case/dhsvm/INPUT"})
    assert "wader 0.1.0 looked at 40 rules (grid: 76 rows x 84 columns; " \
        "input: \N{HORIZONTAL ELLIPSIS}/INPUT)." in \
        read(outcome.wader(found))[0]


def test_what_another_program_calls_itself_and_its_rules(found):
    """All of the answer is its text, and not only what a rule says (review
    of #79)."""
    here = "in /home/anna/my case/dhsvm"
    odd = Rule(f"X-1 {here}", f"a title {here}", "fail", "lost", (
        ("error", "one"),))
    known = Rule(CLOCK, f"the clock {here}", "fail", "late", (
        ("error", "one"),))
    text, tables = answered(found, odd, known, expected=[
        Expected(CLOCK, 1, 0, "read late", "late")])
    there = "in \N{HORIZONTAL ELLIPSIS}/dhsvm"
    assert tables["unexpected"][1][:2] == [f"X-1 {there}", f"a title {there}"]
    assert tables["expected"][1][:2] == [CLOCK, f"the clock {there}"]
    assert tables["rules"][1][:2] == [f"X-1 {there}", f"a title {there}"]
    found.answer = replace(found.answer, version=f"0.1.0 {here}")
    assert f"wader 0.1.0 {there} looked at" in read(outcome.wader(found))[0]
    assert "anna" not in "".join((*outcome.wader(found),
                                  *origin.again(found)))


def test_rules_that_an_answer_lacks_are_named(found):
    text = answered(found)[0]
    assert "The answer lacks" not in text
    found.answer = replace(found.answer, rules=found.answer.rules[2:])
    text = read(outcome.wader(found))[0]
    assert "The answer lacks 2 of the 40 rules that this report knows: " \
        f"{RULES[0]}, {RULES[1]}. Nobody has looked at what they look at." \
        in text


def test_a_known_finding_with_other_words_is_another_one(found):
    """The part shows what was listed and what wader says now, and the
    reason stands beside nothing else."""
    late = Rule(CLOCK, "the clock", "fail", "light at 7.6 h", ((
        "error", "one"),))
    listed = Expected(CLOCK, 1, 0, "read late", "light at 15.6 h")
    text, tables = answered(found, late, expected=[listed])
    assert "Findings that nobody expected Each of them can be a mistake." \
        in text
    assert "its rule, how many errors and warnings, what wader says, and " \
        "why that is accepted" in text
    assert tables["unexpected"][1:] == [[
        CLOCK, "the clock", "1 error", "light at 7.6 hone"]]
    assert "Known findings that came otherwise or not at all" in text
    assert tables["lost"] == [
        ["Rule", "What the configuration lists", "What wader says now",
         "Why it was accepted"],
        [CLOCK, "1 error: light at 15.6 h", "1 error: light at 7.6 h",
         "read late"]]
    assert "expected" not in tables
    # as it was listed
    text, tables = answered(found, late, expected=[replace(
        listed, says="light at 7.6 h")])
    assert "Findings that nobody expected None." in text
    assert tables["expected"][1:] == [[
        CLOCK, "the clock", "1 error: light at 7.6 h", "read late"]]
    assert not {"lost", "unexpected"} & tables.keys()
    # it is gone, and wader was asked for other rules
    assert answered(found, expected=[listed])[1]["lost"][1][2] == \
        "in order: a summary"
    found.answer = replace(found.answer, rules=tuple(
        rule for rule in found.answer.rules if rule.id != CLOCK))
    assert read(outcome.wader(found))[1]["lost"][1][2] == \
        "the answer does not have this rule"


# --------------------------------- runs --------------------------------
def test_a_run_with_faults(found):
    dhsvm, ef5 = found.runs["dhsvm"], found.runs["ef5"]
    dhsvm.finished = False          # all steps are there, but no balance
    dhsvm.wrong = ["the steps are others"]
    dhsvm.newer = ["input/dem.bin", "INPUT"]
    ef5.log = ["no PET file", "an error"]
    found.built["ef5"] = AsBuilt(20, ["control.txt"], ["met/a.tif"])
    text, tables = read(outcome.runs(found))
    rows = {row[0]: row[1:] for row in tables["steps"][1:]}
    assert rows["Steps of the output"] == ["24", "24"]
    assert rows["Came to its end"] == ["no", "yes"]
    assert rows["Input that is newer than the output"] == [
        "input/dem.bin, INPUT", "none"]
    assert rows["Input beside what the build wrote"] == [
        "none of its 14 files is changed", "1 of its 20 files is changed: "
        "control.txt; 1 is missing: met/a.tif"]
    assert "DHSVM: the steps are others." in text
    assert "Its log complains: no PET file; an error." in text


def test_the_flow_of_ef5_over_the_basin(found):
    area = float(found.case.network.outlets.drainage_area.max())
    assert f"The flow at the outlet is {1000 * WAVE.sum() / area:.1f} mm " \
        "over the basin in the whole run." in read(outcome.runs(found))[0]
    found.runs["ef5"].finished, found.runs["ef5"].done = False, 20
    assert "over the basin in the 20 steps that are there." in \
        read(outcome.runs(found))[0]
    found.runs["ef5"].flow = None
    assert "EF5 left no flow at the outlet." in read(outcome.runs(found))[0]


def test_what_does_not_add_up(found):
    """By the balance, and without the rounding of the sums in it."""
    assert "What does not add up is 0.001 mm by DHSVM's own balance, " \
        "0.0222% of the precipitation. That number includes a rounding: in " \
        "each step DHSVM adds up the water in all 4,276 cells, one after " \
        "the other, in a number of seven digits. This sum is off by +0.024 " \
        "mm at the start and by +0.024 mm at the end, and the balance takes " \
        "the one from the other. Added up with more digits, 0.001 mm are " \
        "left, 0.0222% of the precipitation." in \
        read(outcome.runs(found))[0]


MORE = "more than 0.1% of the precipitation and more than 0.5 mm"
LOSES = "this run loses water."
MAKES = "this run makes water."


@pytest.mark.parametrize("rain, error, start, end, part, said, left, more", [
    (113.0, 0.985, -0.911, 0.073, "0.87", "0.985 mm by DHSVM's own balance, "
     "0.8717% of the precipitation", "0.001 mm are left, 0.0009% of the "
     "precipitation.", None),
    # what the balance has is less than what is lost
    (113.0, -0.017, -0.911, 0.07, "-0.02", "0.017 mm by DHSVM's own balance, "
     "0.0150% of the precipitation", "0.998 mm are left, 0.8832% of the "
     "precipitation.", LOSES),
    (0.0, 0.5, 0, 0, NOTHING, "0.500 mm by DHSVM's own balance",
     "0.500 mm are left.", None),
    (4.5, 0.51, 0, 0, "11.33", "0.510 mm by DHSVM's own balance, 11.3333% of "
     "the precipitation", "0.510 mm are left, 11.3333% of the "
     "precipitation.", MAKES),
    (2000.0, -2.1, 0.1, 0.1, "-0.10", "2.100 mm by DHSVM's own balance, "
     "0.1050% of the precipitation", "2.100 mm are left, 0.1050% of the "
     "precipitation.", LOSES)])
def test_what_is_left_of_the_mass_error(found, rain, error, start, end, part,
                                        said, left, more):
    run = found.runs["dhsvm"]
    run.balance = [("Precip/Inflow", rain), ("Mass Error (mm)", error)]
    run.rounding, run.asked = Rounding(12345, start, end), rain
    text, tables = read(outcome.runs(found))
    assert tables["balance"][-1][-1] == part
    assert f"What does not add up is {said}. That number" in text
    assert "in all 12,345 cells" in text
    first, last = (f"{off:+.3f}" if off else "0.000" for off in (start, end))
    assert f"This sum is off by {first} mm at the start and by {last} mm at " \
        "the end" in text
    assert f"Added up with more digits, {left}" + (
        f" That is {MORE}. Rounding does not explain it: {more}"
        if more else " The water of EF5") in text
    # where nothing falls there is no sum of it
    assert ("The precipitation is added up cell by cell" in text) == (rain > 0)


def test_the_sum_of_the_precipitation_is_off_too(found):
    """An even storm of 100 mm over so many cells."""
    run = found.runs["dhsvm"]
    run.balance = [("Precip/Inflow", 98.932), ("Mass Error (mm)", -9.708)]
    run.rounding, run.asked = Rounding(781043, 18.748, 7.968), 100.005
    said = "and the balance takes the one from the other. {}Added up with " \
        "more digits, {} of the precipitation.{} The water of EF5"
    assert said.format(
        "The precipitation is added up cell by cell too, and that sum is off "
        "by -1.073 mm in the whole run. ", "0.001 mm are left, 0.0010%", ""
        ) in read(outcome.runs(found))[0]
    # its rounding does not make 9 mm: another storm came in, and nobody
    # knows how far the sum of that one is off
    run.asked = 90.0
    assert said.format(
        "", "1.072 mm are left, 1.0836%", " The precipitation is added up "
        "cell by cell too, and that sum can be off by up to 2.30 mm. Nobody "
        "can say by how much, because the case may have another one. So water "
        "can be lost here, or none.") in read(outcome.runs(found))[0]
    # more than that
    run.balance = [("Precip/Inflow", 98.932), ("Mass Error (mm)", -13.9)]
    assert said.format(
        "", "3.120 mm are left, 3.1537%", f" That is {MORE}. Rounding does "
        f"not explain it: {LOSES}") in read(outcome.runs(found))[0]


@pytest.mark.parametrize("rain, error, left, more", [
    # 2 mm are lost, or another storm came in: the balance tells neither
    (98.932, -11.708, "2.001 mm are left, 2.0226%", "this run loses water, or "
     "less came in than the case has."),
    (101.0, -9.0, "2.775 mm are left, 2.7475%", "this run makes water, or "
     "more came in than the case has."),
    # what came in is what the case has, as far as anybody can see
    (99.95, -12.0, "1.275 mm are left, 1.2756%", LOSES)])
def test_water_that_did_not_come_in(found, rain, error, left, more):
    run = found.runs["dhsvm"]
    run.balance = [("Precip/Inflow", rain), ("Mass Error (mm)", error)]
    run.rounding, run.asked = Rounding(781043, 18.748, 7.968), 100.005
    assert f"Added up with more digits, {left} of the precipitation. That " \
        f"is {MORE}. Rounding does not explain it: {more} The water of EF5" \
        in read(outcome.runs(found))[0]


def test_a_balance_without_the_precipitation(found):
    """Then there is no share of it, and no sum of it that can be off."""
    run = found.runs["dhsvm"]
    run.balance = [("Mass Error (mm)", -0.985)]
    run.rounding, run.asked = Rounding(12345, 0.911, -0.073), 113.0
    text = read(outcome.runs(found))[0]
    assert "What does not add up is 0.985 mm by DHSVM's own balance. That " \
        "number includes a rounding" in text
    assert "and the balance takes the one from the other. Added up with " \
        "more digits, 0.001 mm are left. The water of EF5" in text


def test_a_dhsvm_that_adds_up_with_more_digits(found):
    run = found.runs["dhsvm"]
    run.balance = [("Precip/Inflow", 113.0), ("Mass Error (mm)", 0.002)]
    run.rounding, run.asked = Rounding(12345, 0.0, 0.0, mended=True), 113.0
    text = read(outcome.runs(found))[0]
    assert "What does not add up is 0.002 mm by DHSVM's own balance, " \
        "0.0018% of the precipitation. In each step DHSVM adds up the water " \
        "in all 12,345 cells, one after the other, and this one has more " \
        "digits for that than the seven of the published DHSVM. This sum is " \
        "off by 0.000 mm at the start and by 0.000 mm at the end, and the " \
        "balance takes the one from the other. The precipitation is added " \
        "up cell by cell too, and that sum is off by 0.000 mm in the whole " \
        "run. Added up with more digits, 0.002 mm are left" in text
    assert "includes a rounding" not in text


@pytest.mark.parametrize("error, off, said", [
    (-0.985, Rounding(12345, most=9.7656, unknown="no state"), "in all 12,345 "
     "cells, one after the other, in a number of seven digits. This sum can "
     "be off at the start and at the end, by up to 9.77 mm together, and "
     "nobody can say by how much it is: no state. So water can be lost here, "
     "or none."),
    (-11.0, Rounding(12345, most=9.7656, unknown="no state"), "by how much it "
     f"is: no state. But even without that much, {MORE} are left: {LOSES}"),
    (11.0, Rounding(12345, most=9.7656, unknown="no state"), "by how much it "
     f"is: no state. But even without that much, {MORE} are left: {MAKES}"),
    (0.1, Rounding(12345, most=0.3, unknown="no state"), "by up to 0.30 mm "
     "together, and nobody can say by how much it is: no state. The water "
     "of EF5"),
    (0.1, Rounding(unknown="mask.bin cannot be read"), "the water in all "
     "cells, one after the other, in a number of seven digits. This sum can "
     "be off at the start and at the end, and nobody can say by how much it "
     "is: mask.bin cannot be read. So water can be lost here, or none.")])
def test_a_rounding_that_nobody_knows(found, error, off, said):
    run = found.runs["dhsvm"]
    run.balance = [("Precip/Inflow", 113.0), ("Mass Error (mm)", error)]
    run.rounding = off
    text = read(outcome.runs(found))[0]
    assert said in text and "Added up with more digits" not in text


def test_why_dhsvm_has_another_sum_of_the_precipitation(found):
    said = "The precipitation here is what DHSVM got. It can differ a " \
        "little from the sum in part 4: DHSVM changes it with the elevation"
    run = found.runs["dhsvm"]
    assert said in read(outcome.runs(found))[0]
    fell, run.balance = run.balance, [
        (name, 0.0 if name == "Precip/Inflow" else value)
        for name, value in run.balance]
    assert said not in read(outcome.runs(found))[0]     # nothing to differ
    run.balance, found.case.forcing = fell, None
    assert said not in read(outcome.runs(found))[0]     # no sum in part 4


def test_a_balance_that_somebody_changed(found):
    """Its lines hang together, so one of them alone cannot be another."""
    run = found.runs["dhsvm"]
    said = "The lines do not add up:"
    assert said not in read(outcome.runs(found))[0]
    run.balance = [(name, 999.0 if name == "ChannelInt" else value)
                   for name, value in run.balance]
    assert f"{said} Total Outflow is 3.189 mm, and its parts come to " \
        "1,001.354 mm. DHSVM writes them all from the same numbers, so " \
        "somebody changed the file." in read(outcome.runs(found))[0]


def test_what_dhsvm_says_of_its_own_balance(found):
    said = "DHSVM says below these lines:"
    assert said not in read(outcome.runs(found))[0]
    found.runs["dhsvm"].log = ["Too much is left in /home/me/x.bin"]
    assert f"{said} Too much is left in \N{HORIZONTAL ELLIPSIS}/x.bin. It " \
        "does so where the soil holds less than nothing" in \
        read(outcome.runs(found))[0]


@pytest.mark.parametrize("model, stamp, hours, said", [
    # as the models write their states: DHSVM on its clock, EF5 in UTC
    ("dhsvm", "05.31.2016.19.00.00", 0, "the state of 2016-05-31 19:00"),
    ("ef5", "20160601_0000", 0, "the state of 2016-05-31 19:00"),
    ("dhsvm", "05.31.2016.20.00.00", 1, "the state of 2016-05-31 20:00, the "
     "end of another run, although this one begins 2016-05-31 19:00"),
    ("ef5", "20170601_0000", 365 * 24, "the state of 2017-05-31 19:00, the "
     "end of another run, although this one begins 2016-05-31 19:00"),
    ("ef5", None, 0, "the state of 2016-05-31 19:00")])
def test_the_state_that_a_run_starts_from(found, model, stamp, hours, said):
    options = replace(getattr(found.config, model),
                      start=GivenStates(Path("states"), stamp))
    found.config = replace(found.config, **{model: options})
    run = found.runs[model]
    run.state = [f"states/{name}.tif" for name in "abcd"], []
    assert outcome.start_of(found, run) == run.begin + hours * HOUR
    assert outcome.beginning(found, run) == said
    assert f" {run.model} begins with {said}." in whole._result(found)
    text = read(origin.limits(found))[0]
    assert f"The first months of {run.model}." not in text
    assert (f"What the real time before the start did to the flow of "
            f"{run.model}." in text) == bool(hours)
    assert ("it is not the real state of this time." in
            read(outcome.runs(found))[0]) == bool(hours)


def test_ef5_began_from_another_state_than_the_configuration_says(found):
    """Its log says so, and every place that names the start does too (N1 of
    the second review)."""
    run = found.runs["ef5"]
    cold = "a cold start: no snow and empty channels"
    assert outcome.beginning(found, run) == cold
    run.state = ["states/a.tif"], []
    said = f"{cold}. But that was not so: it read 1 grid of a state, such " \
        "as states/a.tif"
    assert outcome.beginning(found, run) == said
    rows = {row[0]: row[1:] for row in read(outcome.runs(found))[1]["steps"]}
    assert rows["Begins with"][1] == said
    assert f"EF5 begins with {said}." in whole._result(found)
    found.config = replace(found.config, ef5=replace(
        found.config.ef5, start=GivenStates(Path("states"), None)))
    run.state = [], ["states/a.tif", "states/b.tif"]
    said = "the state of 2016-05-31 19:00. But that was not so: it did not " \
        "find 2 of the 2 grids of the state, such as states/a.tif, and " \
        "began without them"
    assert outcome.beginning(found, run) == said
    # before it has run, and without a log, nobody can say
    run.state = None
    assert outcome.beginning(found, run) == "the state of 2016-05-31 19:00"
    assert outcome.as_it_should(found, run)[0] is None


def test_two_ways_to_count_the_first_water(found):
    """wader's sum and DHSVM's are not the same number, and the page says
    why, where it has both."""
    said = "Initial Storage is another number than wader finds in the files " \
        "of the first state (part 5, DHSVM-STA-003 and DHSVM-STA-004), and " \
        "neither is wrong: a channel takes a part of the soil of its cell " \
        "away. DHSVM leaves the water of that part out, and wader counts " \
        "it. What else lies between the two is the rounding of DHSVM's sum"
    assert found.no_answer and said not in read(outcome.runs(found))[0]
    found.no_answer = None
    answered(found)
    assert f"{said}, +0.024 mm." in read(outcome.runs(found))[0]
    run = found.runs["dhsvm"]
    off, run.rounding = run.rounding, Rounding(unknown="no state")
    assert f"{said}." in read(outcome.runs(found))[0]
    run.rounding = off
    whole, run.balance = run.balance, [
        line for line in run.balance if line[0] != "Initial Storage"]
    assert said not in read(outcome.runs(found))[0]
    run.balance = whole
    answered(found, *(Rule(name, "", "skip", "", ()) for name in (
        "DHSVM-STA-003", "DHSVM-STA-004")))
    assert said not in read(outcome.runs(found))[0]


INTO = "ChannelInt, 0.835 mm, is what runs into the channels, and what " \
    "leaves them at the outlet is 0.682 mm by Streamflow.Only. "
FIRST = "the flow of the first step, which DHSVM does not write there, " \
    "0.029 mm, and the change of the water in the channels from the start " \
    "to the end, {} mm"


def test_what_runs_into_the_channels_and_out_of_them(found):
    said = INTO + f"Between the two lie {FIRST.format('+0.124')}."
    text = read(outcome.runs(found))[0]
    assert said in text and "do not go together" not in text
    # what the numbers come to, as a reader adds them up
    assert 0.682 + 0.029 + 0.124 == pytest.approx(0.835)
    # a run that stopped, and one without the flow of the outlet
    run = found.runs["dhsvm"]
    run.finished = False
    assert "is what runs into the channels" not in \
        read(outcome.runs(found))[0]
    run.finished = True
    run.flow = Series(run.flow.values.rename(
        columns={"outlet_1": "reach_1"}), HOUR)
    assert "is what runs into the channels" not in \
        read(outcome.runs(found))[0]


@pytest.mark.parametrize("more, said", [
    # less leaves than has to, and more
    (-0.5, "1.306"), (0.4, "0.406")])
def test_what_runs_into_the_channels_and_does_not_leave_them(found, more,
                                                             said):
    """Then no word explains the difference: something is wrong."""
    run = found.runs["dhsvm"]
    run.more = more * float(
        found.case.network.outlets.drainage_area.max()) / 1000
    page = "".join(outcome.runs(found))
    assert "<strong>These two numbers do not go together.</strong>" in page
    text = read(page)[0]
    assert INTO + "These two numbers do not go together. With " \
        f"{FIRST.format(f'{more:+.3f}')}, {said} mm have to leave. So water " \
        "is lost or made on its way through the channels, or one of these " \
        "files is not the one that this run wrote." in text
    assert "Between the two" not in text


def test_what_runs_into_the_channels_and_nobody_knows_how_it_leaves(found):
    run = found.runs["dhsvm"]
    run.first = None
    text = read(outcome.runs(found))[0]
    assert INTO + "Nobody can say whether the two go together: Stream.Flow " \
        "does not have the flow of the first step." in text
    assert "Between the two" not in text
    assert "do not go together" not in text


def test_the_water_of_two_outlets(found):
    """The balance is that of both."""
    network, run = found.case.network, found.runs["dhsvm"]
    reaches, outlets = network.reaches, network.outlets
    other = reaches.reach_id[reaches.downstream_id != 0].iloc[0]
    found.case.network = replace(
        network, reaches=reaches.assign(
            downstream_id=reaches.downstream_id.where(
                reaches.reach_id != other, 0)),
        outlets=pd.concat([outlets, outlets.assign(
            reach_id=other, drainage_area=1e5)], ignore_index=True))
    flow = run.flow.values.outlet_1
    run.flow = Series(pd.DataFrame({"outlet_1": flow / 2,
                                    "outlet_2": flow / 2}), HOUR)
    assert INTO.replace("outlet", "outlets") + "Between the two lie" in \
        read(outcome.runs(found))[0]


@pytest.mark.parametrize("into, out, lost", [
    # 0.005 mm, and 0.01% of what runs in where that is more
    (10, 9.4951, False), (10, 9.4949, True), (10, 9.5049, False),
    (10, 9.5051, True), (3000, 2999.201, False), (3000, 2999.199, True),
    (3000, 2999.799, False), (3000, 2999.801, True), (0, -0.5, False),
    (0, -0.51, True), (np.nan, 0, True), (100, np.nan, True),
    # a day after a cold start: 0.022 mm have to leave, and none does
    (0.522, 0, True), (0.522, 0.02, False)])
def test_how_far_the_water_of_the_channels_may_be_apart(into, out, lost):
    water = outcome.Channels(into, out, 0.7, -0.2)
    assert water.unknown == "" and water.lost is lost


# --------------------------------- flow --------------------------------
def test_the_curve_of_the_days_is_a_flow(found, monkeypatch):
    """m3/s, the mean of each whole day; a flow beside it has the colour of
    another one."""
    steps = pd.date_range("2016-05-31T19:00", periods=60, freq=HOUR)
    for name, own, height in (("dhsvm", "outlet_1", 2), ("ef5", "outlet",
                                                         3)):
        found.runs[name].flow = Series(pd.DataFrame(
            {own: 3600.0 * height}, steps), HOUR)
    drawn = []
    monkeypatch.setattr(figures, "lines", lambda days, lines, *more:
                        drawn.append((days, lines)) or "")
    text = read(outcome.flow(found))[0]
    assert "The mean flow of each day at the outlet." in text
    assert "lie on each other" not in text
    (days, lines), = drawn
    assert [name for name, *_ in lines] == ["DHSVM", "EF5"]
    assert list(days) == list(pd.date_range("2016-05-31", periods=4))
    for (_, _, values), height in zip(lines, (2, 3)):
        assert values.fillna(-1).tolist() == [-1, height, height, -1]
    # DHSVM is there already, and not once more as what EF5 stands beside
    flows = [found.runs[name].flow.values.iloc[:, 0]
             for name in ("ef5", "dhsvm")]
    found.flows = [Compared("EF5", "DHSVM", "model", named=False, places=(
        Place("the outlet", 1.0, None, None, Pair(*flows, 60, HOUR),
              60 * HOUR, {}, {}, {}),))]
    read(outcome._chart(found))
    assert [name for name, *_ in drawn[-1][1]] == ["DHSVM", "EF5"]


@pytest.mark.parametrize("height, said", [
    (2, "The curves of DHSVM and EF5 lie on each other: they are the same."),
    (2.0149, "The curves of DHSVM and EF5 lie on each other: no day differs "
     "by more than 0.015 m\N{SUPERSCRIPT THREE}/s."), (2.03, None)])
def test_curves_that_lie_on_each_other(found, height, said):
    """One hides the other, and a reader looks for it."""
    steps = pd.date_range("2016-05-31T19:00", periods=60, freq=HOUR)
    for name, own, value in (("dhsvm", "outlet_1", 2),
                             ("ef5", "outlet", height)):
        found.runs[name].flow = Series(pd.DataFrame(
            {own: 3600.0 * value}, steps), HOUR)
    text = read(outcome._chart(found))[0]
    assert text.endswith(said or "at the outlet.")


def test_the_first_days_after_a_cold_start_have_next_to_no_flow(found):
    """The channels lose the water that they begin with, nine tenths of it in
    every hour, and no other follows. The report of such a first try ended
    here with an error."""
    steps = pd.date_range("2016-05-31T19:00", periods=60, freq=HOUR)
    found.runs = {"dhsvm": found.runs["dhsvm"]}
    found.runs["dhsvm"].flow = Series(pd.DataFrame(
        {"outlet_1": 2000 * 0.1 ** np.arange(60.0)}, steps), HOUR)
    page = "".join(outcome._chart(found))
    assert "The mean flow of each day at the outlet." in page
    assert ">0.00020<" in page and ">0.00000<" in page


def test_curves_without_a_common_day():
    first, second = (pd.Series([0.0, 0.0], pd.date_range(day, periods=2))
                     for day in ("2016-06-01", "2016-06-03"))
    lines = [("DHSVM", "", first), ("EF5", "", second)]
    assert outcome._together(lines) == ""
    assert outcome._together([lines[0], ("EF5", "", first)]) == \
        " The curves of DHSVM and EF5 lie on each other: they are the same."


@pytest.mark.parametrize("odd, said", [
    (1, "The curves of DHSVM and EF5 lie on each other on 39 of 40 days: "
     "there they differ by at most 60.000 m\N{SUPERSCRIPT THREE}/s, 1% of "
     "the highest day of this figure. They are furthest apart on 2016-06-03, "
     "by 1,000.000 m\N{SUPERSCRIPT THREE}/s: 5,000.000 and 6,000.000."),
    (2, "They are furthest apart on 2016-06-04, by 1,001.000 "
     "m\N{SUPERSCRIPT THREE}/s: 5,000.000 and 6,001.000."),
    (3, None)])
def test_curves_that_lie_on_each_other_on_most_days(found, odd, said):
    """In a figure of a year a few days apart are hardly seen."""
    days = pd.date_range("2016-06-01T00:00", periods=40 * 24, freq=HOUR)
    flow = np.full(len(days), 5000.0)
    for name, own, more in (("dhsvm", "outlet_1", 0), ("ef5", "outlet", 1)):
        values = flow.copy()
        for n in range(odd):
            values[(2 + n) * 24:(3 + n) * 24] += more * (1000 + n)
        found.runs[name].flow = Series(pd.DataFrame(
            {own: 3600 * values}, days), HOUR)
    text = read(outcome._chart(found))[0]
    assert text.endswith(said or "at the outlet.")


@pytest.mark.parametrize("clock, more", [
    (WEST, ""), (timedelta(0), " The days of a gauge are those of its own "
                 "clock, UTC.")])
def test_the_days_of_a_flow_on_another_clock(found, monkeypatch, clock, more):
    """They begin at another moment, and the figure says so. A day of which
    nothing is there has no flow."""
    steps = pd.date_range("2016-05-31T19:00", periods=100, freq=HOUR)
    flow = pd.Series(3600.0, steps)
    found.runs = {"dhsvm": found.runs["dhsvm"]}
    found.runs["dhsvm"].flow = Series(pd.DataFrame({"outlet_1": flow}), HOUR)
    drawn = []
    monkeypatch.setattr(figures, "lines", lambda days, lines, *more:
                        drawn.append([[name, *values.fillna(-1)]
                                      for name, _, values in lines]) or "")

    def beside(flow, step=HOUR):
        flow = 2 * flow
        found.flows = [Compared("DHSVM", "a gauge", "gauge", clock=clock,
                                places=(Place("the outlet", 1.0, None, None,
                                              Pair(flow, flow, 100, step),
                                              100 * HOUR, {}, {}, {}),))]
        return read(outcome._chart(found))[0]
    said = "The mean flow of each day at the outlet."
    assert beside(flow[flow.index.day != 2]).endswith(said + more)
    assert drawn.pop() == [["a gauge", -1, 2, -1, 2, -1],
                           ["DHSVM", -1, 1, 1, 1, -1]]
    # of what has no whole day there is no curve, and no word
    assert beside(flow[:20]).endswith(said)
    assert [name for name, *_ in drawn.pop()] == ["DHSVM"]
    assert beside(6 * flow[5:77:6], 6 * HOUR).endswith(said + more)
    assert drawn.pop()[0] == ["a gauge", -1, 2, 2, 2, -1]


def test_an_example_for_low_and_for_high_flow(found):
    """Of each of the two flows, in m3/s, at the first place of the first
    comparison that has one."""
    steps = pd.date_range("2016-05-31T19:00", periods=100, freq=HOUR)
    flow = pd.Series(np.where(steps.day == 2, 3600.0, 7200.0), steps)
    found.flows = [
        Compared("DHSVM", "a lost one", "model", problem="it is not there"),
        Compared("DHSVM", "a gauge", "gauge", places=(Place(
            "reach 7", 1.0, None, None, Pair(flow, 3 * flow, 100, HOUR),
            100 * HOUR, {}, {}, {}),))]
    cubic = "m\N{SUPERSCRIPT THREE}/s"
    text = read([outcome._measures(found)])[0]
    # of the three whole days one has half of the flow of the others: the
    # day that 5% of them stay below is a tenth of the way between the two
    assert f"that day has 1.100 {cubic} at reach 7, and 3.300 {cubic} in " \
        "the other flow." in text
    assert f"the steps from 2.000 {cubic} on, and from 6.000 {cubic} on in " \
        "the other flow." in text


def test_a_flow_on_another_clock_for_a_part_of_the_time(found):
    path = found.path.parent / "gauge.csv"
    steps = pd.date_range("2016-06-01T00:00", periods=15, freq=HOUR)
    path.write_text("time,flow\n" + "\n".join(
        f"{moment:%Y-%m-%dT%H:%M},0.03" for moment in steps))
    found.config = replace(found.config, report=replace(
        found.config.report, leave_out=0, flows=(OtherFlow(
            "a gauge", "gauge", "table", path, timedelta(0),
            (Point(None, "flow"),)),)))
    found.flows = _with_others(found)
    text, tables = read(outcome.flow(found))
    assert text.count("Not the whole time is compared: the outlet, 14 of 23 "
                      "steps.") == 1            # of DHSVM
    assert text.count("Not the whole time is compared: the outlet, 15 of 24 "
                      "steps.") == 1            # of EF5
    assert "The other flow, a gauge, is measured at a gauge. The " \
        "configuration does not say where it comes from." in text
    # its months, where the case has five steps of May
    assert "The same by month, on a clock of UTC." in text
    assert [row[0] for row in tables["flow_1_months"][1:]] == ["2016-06"]
    assert "The whole time counts." in text
    found.config = replace(found.config, report=replace(
        found.config.report, leave_out=5))
    assert "The first 5 days of a run are left out" in \
        read(outcome.flow(found))[0]


# ------------------------------- the origin ----------------------------
def test_what_is_said_of_a_source(found):
    item = {"title": "a map", "version": "", "licence": "", "url": "",
            "retrieved": "", "sha256": "", "files": {}}
    known = {**item, "version": "1", "licence": "CC0"}
    found.manifest["sources"] = {
        "configuration": item,
        "a": {**known, "url": "s3://bucket/a.zarr"},
        "b": {**known, "url": "https://example.org/b", "retrieved":
              "2026-12-28", "sha256": "abc", "files": {"x": "1", "y": "2"}},
        "c": {**known, "licence": "not stated"},
        "d": {**item, "version": "2", "title": "another"}}
    made = "".join(origin.sources(found))
    text, tables = read([made])
    assert tables["data"][1:] == [
        ["configuration", "a map", NOTHING, NOTHING],
        ["a", "a maps3://bucket/a.zarr", "1", "CC0"],
        # what several have in common stands with the first of them
        ["b", "as the one abovehttps://example.org/bFetched on 2026-12-28, "
         "from 2 files of the server; manifest.json has the checksum of each."
         "abc"],
        ["c", "as the one above", "not stated"], ["d", "another", "2"]]
    for cell in ('"3">1', '"2">CC0', '"2">not stated'):
        assert f"<td rowspan={cell}</td>" in made
    assert "Terms that nobody stated: c, d." in text
    assert 'href="https://example.org/b"' in made and 'href="s3' not in made


def test_a_long_list_is_cut_short():
    assert origin._shortened(list("abcde")) == "a, b, c, d, e"
    assert origin._shortened(list("abcdef")) == "a, b, c, d and 2 more"


def test_what_the_user_gave_and_what_is_a_default(found):
    found.read = "routing:\n  engine: pyflwdir\n"
    rows = {row[0]: row[3] for row in read(origin.parameters(found))[1][
        "settings"][1:]}
    assert rows["routing.engine"] == "the user"
    assert rows["routing.max_stranded_share"] == "a default of Forktail"
    options = {row[0]: row[3] for row in read(origin.parameters(found))[1][
        "options"][1:]}
    assert options["Gradient"] == \
        "a default of Forktail, models.dhsvm.gradient"
    assert options["Shading"] == "set by Forktail"


def test_a_parameter_of_ef5_is_the_number_times_the_grid(found, tmp_path):
    """EF5 takes the product, and ALPHA in the channels alone."""
    shutil.copytree(found.folder / "ef5", tmp_path / "ef5")
    path = tmp_path / "ef5" / "control.txt"
    path.write_text(re.sub(r"(?m)^(LEAKI|ALPHA)=1 ", r"\1=2 ",
                           path.read_text()))
    cells, there = found.case.network.channel_cells, {}
    for name in "leaki", "alpha":
        with rasterio.open(tmp_path / "ef5" / "parameters"
                           / f"{name}.tif") as src:
            there[name] = src.read(1).astype("float64")
    there = {
        "LEAKI": there["leaki"][found.case.fields["basin_mask"].values == 1],
        "ALPHA": there["alpha"][cells.row, cells.col]}
    found.config = replace(found.config, output_dir=tmp_path)
    rows = {row[0]: row[1] for row in read(origin.parameters(found))[1][
        "ef5"][1:]}
    for name, values in there.items():
        assert rows[name] == " / ".join(f"{2 * v:.4g}" for v in (
            values.min(), np.median(values), values.max()))


def test_a_case_with_the_snow_of_ef5(tmp_path):
    """The parameters of the snow, what the build says of them, a file of the
    temperature that EF5 did not find, and one that somebody changed."""
    out, path = build(tmp_path, models={"dhsvm": DHSVM, "ef5": SNOWY})
    run_dhsvm(out / "dhsvm")
    run_ef5(out / "ef5",
            log=GOOD_LOG + " Missing Temp file(a)... Assuming zeros.")
    one, *_ = sorted((out / "ef5" / "temp").iterdir())
    with rasterio.open(one, "r+") as file:
        file.write(file.read(1) + 10, 1)
    found = look(path)
    rows = {row[0]: row[1:] for row in read(origin.parameters(found))[1][
        "ef5"][1:]}
    assert rows["MFMAX"] == [
        "1.2", "mm degC-1 (6 h)-1, melt factor of June 21", "the user"]
    text = read(origin.limits(found))[0]
    assert "What snow does to the flow of EF5." not in text
    assert "The melt factor of EF5's Snow-17 is not the published one" in text
    made = {item.what: item for item in checks(found)}
    log = made["The log of EF5"]
    assert (log.word, log.found) == (
        FAILED, "1 step without a Temp file, read as zeros")
    same = made["The input of EF5 is the one that the build wrote"]
    assert same.word == FAILED and same.found.endswith(
        f" is changed: temp/{one.name}")


def test_the_parameters_in_a_control_file(tmp_path):
    path = tmp_path / "control.txt"
    path.write_text("[CrestParamSet a]\nGAUGE=outlet\nWM=2 # mm; x\n"
                    "WM_GRID=wm.tif # of the soil\nB=0.5\n[Task b]\nC=1\n")
    assert origin.ef5_parameters(path) == [
        ("CrestParamSet", "WM", "2", "mm; x", "wm.tif", "of the soil"),
        ("CrestParamSet", "B", "0.5", "", None, "")]
    assert origin._three(np.array([4.0, 1, 2, 9])) == "1 / 3 / 9"
    assert origin._three(np.array([4.0, 1, 4])) == "1 in 1 cell, 4 in 2 cells"
    assert origin._three(np.array([4.0, 4])) == "4"


def named_by(found, output, wader=None):
    """Let the configuration of a case name another folder for its output,
    and a file for the answer of wader."""
    data = yaml.safe_load(found.read)
    data["case"]["output_dir"] = output
    found.read = yaml.safe_dump(data)
    found.now = yaml.safe_dump(
        data | ({"report": {"wader": wader}} if wader else {}))


# What a configuration calls the output and the file for the answer of wader;
# and what the page says of them: the output, the folder that the commands have
# to make for the answer, and its file, seen from the input of DHSVM.
WAYS = [
    ("out", None, "out", None, "../wader.json"),
    ("./runs/one/", "wader.json", "runs/one", None, "../../../wader.json"),
    ("out", "asked/it.json", "out", "asked", "../../asked/it.json"),
    ("a/b", "./a/c/it.json", "a/b", "a/c", "../../c/it.json"),
    ("out", "my case/it.json", "out", "'my case'", "'../../my case/it.json'"),
    ("out", "out/it.json", "out", None, "../it.json"),
    ("out", "out/dhsvm/it.json", "out", None, "it.json"),
    ("out", "out/asked/it.json", "out", "out/asked", "../asked/it.json"),
    ("deep/runs/second", "deep/it.json", "deep/runs/second", None,
     "../../../it.json"),
    ("deep/runs/second", "deep/runs/a/it.json", "deep/runs/second",
     "deep/runs/a", "../../a/it.json"),
    ("out", "-asked/it.json", "out", "./-asked", "../../-asked/it.json"),
    ("out", "-it.json", "out", None, "../../-it.json"),
    ("out", "../it.json", "out", None, "../../../it.json"),
    ("out", "../new/it.json", "out", "../new", "../../../new/it.json"),
    ("out", "/data/Jane Doe/it.json", "out", None, "*/it.json"),
    ("out", "/it.json", "out", None, "/it.json"),
    ("out", "~/asked/it.json", "out", "~/asked", "~/asked/it.json"),
    ("out", "~/it.json", "out", None, "~/it.json"),
    # the name of a user, which the page has as ~ in the configuration too
    ("out", "anna/it.json", "out", None, "~/it.json"),
    ("out", "a/anna/it.json", "out", "'a/~'", "'../../a/~/it.json'"),
    ("../runs/b", "anna/a/it.json", "../runs/b", "~/a", "~/a/it.json"),
    ("anna/out", "wader.json", "~/out", None, '"$OLDPWD"/wader.json'),
    # nobody knows what the folder of the configuration will be called; the
    # shell comes from there
    ("../runs/b", "wader.json", "../runs/b", None, '"$OLDPWD"/wader.json'),
    ("../runs/b", "my case/it.json", "../runs/b", "'my case'",
     "\"$OLDPWD\"/'my case/it.json'"),
    ("../runs/b", "../runs/b/it.json", "../runs/b", None,
     '"$OLDPWD"/../runs/b/it.json'),
    ("../runs/b", "../new/it.json", "../runs/b", "../new",
     '"$OLDPWD"/../new/it.json'),
    ("../runs/b", None, "../runs/b", None, "../wader.json"),
    ("~/runs/b", "wader.json", "~/runs/b", None, '"$OLDPWD"/wader.json'),
    ("/data/Jane Doe/b", "wader.json", "*/b", None, '"$OLDPWD"/wader.json'),
    ("/out", "wader.json", "/out", None, '"$OLDPWD"/wader.json'),
    ("/out", "a/it.json", "/out", "a", '"$OLDPWD"/a/it.json')]


@pytest.mark.parametrize("output, wader, folder, new, answer", WAYS)
def test_the_commands_go_where_the_configuration_says(
        found, output, wader, folder, new, answer):
    """The page has the configuration of the build. The output can have got
    another name since, and the commands had that one; and of an output
    beside the folder of the configuration they had the end alone (review of
    #86). A folder of its own for the answer was made by nobody (second look
    at #86)."""
    named_by(found, output, wader)
    found.clean = Paths({}, ["anna"])
    folder, answer = (name.replace("*", "\N{HORIZONTAL ELLIPSIS}")
                      for name in (folder, answer))
    commands, shown = pasted(origin.again(found))
    assert commands.splitlines() == [
        "forktail build case.yaml", *([f"mkdir -p {new}"] if new else []),
        f"cd {folder}/dhsvm",
        f"wader check dhsvm INPUT --json > {answer}", "DHSVM INPUT", "cd -",
        f"cd {folder}/ef5", "ef5 control.txt > ef5.log", "cd -",
        "forktail report case.yaml"]
    assert str(PurePath(yaml.safe_load(shown)["case"]["output_dir"])) == \
        folder
    text, tables = read(origin.again(found))
    assert [row[0] for row in tables["results"]] == ["File", *(
        f"{folder}/{name}" for name in (
            "build.sha256", "dhsvm/output/Streamflow.Only",
            "dhsvm/output/Mass.Final.Balance", "ef5/output/discharge.csv"))]
    assert "Jane" not in text


PROGRAMS = {                    # what the commands need of each of them
    "forktail": 'case $1 in build) test -f "$2" && test ! -e "$OUTPUT" && '
                'mkdir -p "$OUTPUT/dhsvm" "$OUTPUT/ef5" && '
                'touch "$OUTPUT/dhsvm/INPUT";; *) cat "$ANSWER";; esac',
    "wader": 'test -f "$3" && echo "an answer"', "DHSVM": 'test -f "$1"',
    "ef5": "true"}


@pytest.mark.parametrize("output, wader", [
    way[:2] for way in WAYS
    if not any(name and name.startswith("/") for name in way[:2])])
def test_a_shell_takes_the_commands(found, tmp_path, monkeypatch, output,
                                    wader):
    """Somebody types them in a new folder that has the configuration of the
    page. The answer of wader has to come to where that one says."""
    named_by(found, output, wader)
    found.clean = Paths({}, ["anna"])
    commands, shown = pasted(origin.again(found))
    case, home, there = (tmp_path / name for name in (
        "cases/mine", "home", "programs"))
    for folder in case, home, there:
        folder.mkdir(parents=True)
    (case / "case.yaml").write_text(shown)
    for name, does in PROGRAMS.items():
        (there / name).write_text(f"#!/bin/sh\n{does}\n")
        (there / name).chmod(0o755)
    shown = yaml.safe_load(shown)
    output = shown["case"]["output_dir"]
    answer = shown.get("report", {}).get("wader", f"{output}/wader.json")
    monkeypatch.setenv("HOME", str(home))
    done = subprocess.run(["sh", "-e"], input=commands, cwd=case, env={
        "PATH": f"{there}:{os.environ['PATH']}", "HOME": str(home),
        "OUTPUT": str(case / os.path.expanduser(output)),
        "ANSWER": str(case / os.path.expanduser(answer))},
        capture_output=True, text=True, check=False)
    assert (done.returncode, done.stderr) == (0, ""), commands
    assert done.stdout.splitlines()[-1] == "an answer"


def test_names_that_begin_like_an_option(found, tmp_path):
    """`cd -out/dhsvm` is an error in a shell (review of #89)."""
    found.path = tmp_path / "-case.yaml"
    named_by(found, "-my out", "-a b/it.json")
    assert pasted(origin.again(found))[0].splitlines() == [
        "forktail build ./-case.yaml", "mkdir -p './-a b'",
        "cd './-my out/dhsvm'",
        "wader check dhsvm INPUT --json > '../../-a b/it.json'",
        "DHSVM INPUT", "cd -", "cd './-my out/ef5'",
        "ef5 control.txt > ef5.log", "cd -",
        "forktail report ./-case.yaml"]


@pytest.mark.parametrize("output, wader, told", [
    ("out", None, False), ("out", "asked/it.json", False),
    ("out", "/data/Jane Doe/it.json", True), ("/data/Jane/b", None, True),
    ("/data/Jane/b", "/data/Jane/it.json", True)])
def test_a_folder_of_the_commands_that_the_page_leaves_out(
        found, output, wader, told):
    """`> .../it.json` stops: nobody has that folder (review of #89)."""
    named_by(found, output, wader)
    text = read(origin.again(found))[0]
    assert ("in this order. Take a folder of your own in the place of "
            "\N{HORIZONTAL ELLIPSIS}, here and in the configuration:"
            in text) == told
    assert ("in this order:" in text) != told


def test_an_output_that_is_a_link(found, tmp_path):
    """To a large disk. To whoever types the commands it is a folder."""
    case, disk = tmp_path / "case", tmp_path / "far" / "away" / "disk"
    for folder in case, disk:
        folder.mkdir(parents=True)
    (case / "out").symlink_to(disk)
    found.path = case / "case.yaml"
    named_by(found, "out", "wader.json")
    assert "wader check dhsvm INPUT --json > ../../wader.json" in \
        pasted(origin.again(found))[0].splitlines()


def test_the_folder_of_the_commands_after_a_change(found):
    """The configuration of the build counts, and that of now where the build
    kept none."""
    named_by(found, "out")
    data = yaml.safe_load(found.now)
    data["case"]["output_dir"] = "final"
    found.now = yaml.safe_dump(data)
    assert "\ncd out/dhsvm\n" in pasted(origin.again(found))[0]
    found.read = None
    assert "\ncd final/dhsvm\n" in pasted(origin.again(found))[0]


def test_names_with_spaces_in_the_commands(found, tmp_path):
    """Without quotes a shell takes them for two names (review of #79)."""
    found.path = tmp_path / "my case.yaml"
    named_by(found, "my out", "what it said.json")
    assert pasted(origin.again(found))[0].splitlines() == [
        "forktail build 'my case.yaml'", "cd 'my out/dhsvm'",
        "wader check dhsvm INPUT --json > '../../what it said.json'",
        "DHSVM INPUT", "cd -", "cd 'my out/ef5'",
        "ef5 control.txt > ef5.log", "cd -",
        "forktail report 'my case.yaml'"]
    # what stands for the folders above is no name, and ~ none for a shell
    named_by(found, "/data/Jane/my out")
    assert "cd \N{HORIZONTAL ELLIPSIS}/'my out/dhsvm'" in \
        pasted(origin.again(found))[0].splitlines()
    assert origin._typed("~/my runs/a") == "~/'my runs/a'"
    assert origin._typed("~/runs/a") == "~/runs/a"
    assert origin._typed("~a/b") == "'~a/b'" and origin._typed("~") == "~"
    assert origin._typed("../a b/c") == "'../a b/c'"


def pasted(made):
    """The blocks of a part that are to be copied, in their order."""
    return [html.unescape(block) for block in re.findall(
        r"<pre[^>]*>(.*?)</pre>", "".join(made), re.S)]


def test_the_run_that_comes_first_is_the_first_that_is_told(found, tmp_path):
    """The commands of a case do not give the states that it starts from. A
    reader who only followed them had none (T19, the second reader), so the
    run before stands before them, with its own."""
    text = read(origin.again(found))[0]
    assert "That run comes first" not in text and len(
        pasted(origin.again(found))) == 2
    assert "states at the start among them" not in text
    assert "Then this case" not in text and "The commands" in re.findall(
        "<h3>(.*?)</h3>", "".join(origin.again(found)))
    assert "The commands, in the folder of case.yaml and in this order:" \
        in text
    states = tmp_path / "Jane Doe" / "first" / "out" / "dhsvm" / "output"
    states.mkdir(parents=True)
    found.config = replace(found.config, dhsvm=replace(
        found.config.dhsvm, start=GivenStates(states, None)))

    # the configuration may have got the state after the build
    assert "in output. That run comes first." in read(origin.again(found))[0]

    def named(folder, output="out"):    # as the configuration says it
        data = yaml.safe_load(found.read)
        data["case"]["output_dir"] = output
        data["models"]["dhsvm"]["start"] = {"folder": folder}
        found.read = yaml.safe_dump(data)
        return read(origin.again(found))[0]
    said = ("DHSVM starts from the state that another run left at its end, "
            "in {}. That run comes first. ")
    assert said.format("../first/out/dhsvm/output") in named(
        "../first/out/dhsvm/output")
    named(str(states))
    here = said.format("\N{HORIZONTAL ELLIPSIS}/output")
    text = read(origin.again(found))[0]
    assert f"{here}How it was made this report cannot say: no " \
        "configuration was found there." in text
    assert "EF5 starts from the state" not in text and "Jane" not in text
    assert len(pasted(origin.again(found))) == 2

    # the build of that run kept its configuration, two folders up
    kept = states.parents[1] / "build.yaml"
    named("../first/out/dhsvm/output")
    then = yaml.safe_load(found.read)
    then["models"]["dhsvm"]["start"] = "cold"
    kept.write_text(yaml.safe_dump(
        then | {"report": {"flows": [{"path": "flow.csv"}]}}))
    text = read(origin.again(found))[0]
    changed = ("Its configuration, called before_case.yaml here, is the one "
               "at the end of this part with this change: "
               "models.dhsvm.start: cold. models.dhsvm.start is one line "
               "there, in the place of folder, which case.yaml has below it. "
               "Save before_case.yaml in ../first, ")
    assert said.format("../first/out/dhsvm/output") + changed + (
        "seen from the folder of case.yaml. It looks for its files from "
        "there, so valley.txt has to be there too, as a copy or a link. The "
        "commands, in the folder of before_case.yaml and in this order:"
        ) in text
    assert "files that the models read, the states at the start among them." \
        in text
    first, second, _ = pasted(origin.again(found))
    assert first == ("forktail build before_case.yaml\ncd out/dhsvm\n"
                     "DHSVM INPUT\ncd -")
    assert second.startswith("forktail build case.yaml\ncd out/dhsvm\n"
                             "wader check dhsvm INPUT --json > ")
    assert second.endswith("\nforktail report case.yaml")
    assert text.index("First the run that leaves the state") \
        < text.index("That run comes first") \
        < text.index("forktail build before_case.yaml") \
        < text.index("Then this case") \
        < text.index("forktail build case.yaml")

    # what this case says of its report is no change
    found.read += "report:\n  leave_out_days: 3\n"
    assert changed in read(origin.again(found))[0]


def test_the_run_before_can_have_other_files(found, tmp_path):
    """Those have to lie beside it, and not the ones of this case."""
    states = tmp_path / "first" / "out" / "dhsvm" / "output"
    states.mkdir(parents=True)
    now, then = yaml.safe_load(found.read), yaml.safe_load(found.read)
    now["models"]["dhsvm"]["start"] = {"folder": "../first/out/dhsvm/output"}
    now["dem"]["path"], then["dem"]["path"] = "maps/a.tif", "coarse/b.tif"
    (states.parents[1] / "build.yaml").write_text(yaml.safe_dump(then))
    found.read = yaml.safe_dump(now)
    found.config = replace(found.config, dhsvm=replace(
        found.config.dhsvm, start=GivenStates(states, None)))
    assert "so coarse, valley.txt have to be there too, as copies or links" \
        in read(origin.again(found))[0]


def test_what_somebody_needs_is_told_before_the_first_command(found):
    """A reader typed the commands, and only behind them stood that the files
    are not in the report, and that a script makes them (T19, the third
    reader)."""
    found.config = replace(found.config, report=replace(
        found.config.report, preparation="make.py writes them"))
    made = "".join(origin.again(found))
    assert re.findall("<h3>(.*?)</h3>", made) == [
        "What has to be there first", "The commands", "What has to come out",
        "The configuration"]
    text = read(made)[0]
    assert text.index("which this report does not have. How they were made, "
                      "in the words of the user") \
        < text.index("make.py writes them") \
        < text.index("For the commands below, save that configuration") \
        < text.index("What the case was made with") \
        < text.index("so it has to be on the PATH") \
        < text.index("forktail build case.yaml")


def test_where_the_files_of_the_configuration_have_to_lie(found, tmp_path):
    """The configuration of the small case names three, two of them by the
    whole path."""
    said = ("The configuration at the end of this part names {}, which this "
            "report does not have. How they were made the configuration does "
            "not say (report.preparation). For the commands below, save that "
            "configuration as case.yaml, with all of these files {}. Part 8 "
            "says where the data and the flows come from, and has the "
            "checksum of each. A build writes into no folder that is there "
            "already, so move an output folder from before away first.")

    def told(dem, polygon, station, more=None):
        data = yaml.safe_load(found.read)
        data["dem"]["path"], data["basin"]["polygon"] = dem, polygon
        data["forcing"]["stations"][0]["path"] = station
        found.read = yaml.safe_dump(data)
        found.now = yaml.safe_dump(
            data | ({"report": more} if more else {}))
        return read(origin.again(found))[0]
    each = said.format("3 files", "where it says")
    assert said.format("3 files", "in the folder given beside it") in told(
        "given/dem.tif", "./given/basin.gpkg", "given/met/valley.txt")
    # the section `report` of now belongs to it
    assert said.format("4 files", "in the folder given beside it") in told(
        "given/dem.tif", "given/basin.gpkg", "given/valley.txt",
        {"wader": "wader.json", "flows": [{"path": "given/gauge.csv"}]})
    for others in (("given/dem.tif", "maps/basin.gpkg", "given/valley.txt"),
                   ("given/dem.tif", "../given/basin.gpkg", "given/a.txt"),
                   ("given/dem.tif", "~/given/basin.gpkg", "given/a.txt"),
                   ("given/dem.tif", f"{tmp_path}/basin.gpkg", "given/a.txt"),
                   ("../given/dem.tif", "../given/basin.gpkg", "../given/a"),
                   ("given/dem.tif", "basin.gpkg", "given/a.txt"),
                   ("./dem.tif",) * 3):
        assert each in told(*others)
    # the folder that this case keeps its downloads in may be far away
    data = yaml.safe_load(found.read)
    assert "downloads" not in told("dem.tif", "basin.gpkg", "a.txt")
    for cache, name in (("../../cache", "../../cache"),
                        (f"{Path.home()}/cache", "~/cache"),
                        ("/data/Jane/cache", "\N{HORIZONTAL ELLIPSIS}/cache")):
        data["case"]["cache_dir"] = cache
        found.read = yaml.safe_dump(data)
        assert (f"{each} What it downloads it keeps in {name} "
                "(case.cache_dir), and any other folder does as well.") in \
            told("dem.tif", "basin.gpkg", "a.txt")
    found.now = found.now.replace("/data/Jane/cache", "elsewhere")
    assert "elsewhere" not in read(origin.again(found))[0]
    # a folder can have the name of a user
    text = told(*(f"{Path.home().name}/{name}" for name in "abc"))
    assert "in the folder ~ beside it" in text
    found.read = "dem: {path: given/dem.tif}"
    text = read(origin._there_first(found))[0]
    assert "names 1 file, which this report does not have. How it was made " \
        "the configuration" in text
    assert "with this file in the folder given beside it. Part 8" in text
    found.read = None
    text = read(origin.again(found))[0]
    assert "Which files the build read this report cannot say: the " \
        "configuration was not kept. How they were made the configuration " \
        "does not say" in text and "save that" not in text


def test_how_to_get_the_same_elevation_map_again(found):
    """USGS puts new surveys into the map, and the first build took the
    newest."""
    data = yaml.safe_load(found.read)
    data["dem"] = {"map": "3dep"}
    found.manifest["sources"]["dem"]["version"] = "2021-03-05 to 2024-06-11"
    chosen = {"value": "newest", "units": "", "reason": "configuration"}

    def told():
        found.read = found.now = yaml.safe_dump(data)
        return read(origin._there_first(found))[0]
    # a file of the user has a day of its own, or none
    assert "as_of" not in told()
    found.manifest["parameters"]["dem.as_of"] = chosen
    assert told().endswith(
        " The elevation map was the newest when it was fetched. With as_of: "
        "2024-06-11 under dem a build takes the same one again, also when "
        "there is a newer one.")
    chosen["value"] = data["dem"]["as_of"] = "2024-06-11"
    assert "newest" not in told()


@pytest.mark.parametrize("names, said", [
    (("given/a.tif", "given/b.gpkg", "given/met/c.txt"),
     ", so given has to be there too, as a copy or a link"),
    (("a.tif", "given/b.gpkg", "given/c.txt"),
     ", so a.tif, given have to be there too, as copies or links"),
    ([f"{name}.txt" for name in "abcd"],
     ", so a.txt, b.txt, c.txt, d.txt have to be there too, as copies or "
     "links"),
    ([f"{name}.txt" for name in "abcdefg"],
     ", so a.txt, b.txt, c.txt, d.txt and 3 more have to be there too, as "
     "copies or links"),
    (("a..b.tif",), ", so a..b.tif has to be there too, as a copy or a "
     "link"),
    # what lies elsewhere is found there
    (("/data/a.tif", "~/c.txt"), ""),
    # but a name with .. leads to another place from there
    (("/data/a.tif", "../b.gpkg", "~/c.txt"),
     ", so ../b.gpkg has to be there too, as a copy or a link, its name "
     "counted from that folder"),
    (("given/a.tif", "../b/c.gpkg", "./../b/c.gpkg", "given/../../d.txt"),
     ", so given, ../b/c.gpkg, given/../../d.txt have to be there too, as "
     "copies or links, each name counted from that folder"),
    (("/data/a.tif", "given/b.gpkg", "~/c.txt"),
     ", so given has to be there too, as a copy or a link"),
    ((f"{Path.home().name}/a.tif",),
     ", so ~ has to be there too, as a copy or a link")])
def test_what_the_run_before_needs_beside_it(found, names, said):
    """Its configuration has the same names, and it lies in another folder."""
    assert html.unescape(re.sub(
        "<.*?>", "", origin._there_too(found, names))) == said


def test_every_file_that_a_configuration_names():
    assert [*origin.named({
        "dem": {"path": "dem.tif", "source": "a/b"},
        "basin": {"polygon": "basin.gpkg"}, "case": {"output_dir": "out"},
        "soil": {"path": None, "depth": {"path": "depth.tif"}},
        "forcing": {"stations": [{"name": "a", "path": "a.txt"},
                                 {"name": "b", "path": "b.txt"}]},
        "models": {"dhsvm": {"start": {"folder": "states"}}, "ef5": {
            "parameters": {"wm": {"path": "wm.tif"}, "ke": 1}}}})] == [
        "dem.tif", "basin.gpkg", "depth.tif", "a.txt", "b.txt", "wm.tif"]


def test_a_value_in_the_place_of_a_section(found, tmp_path):
    """`start: cold` goes in for the folder and the stamp below `start`. Who
    adds it to them has a configuration that nothing reads (T19, the third
    reader)."""
    def begin(**models):
        """This case starts from states, and the run before was so."""
        states = tmp_path / "first" / "out" / "dhsvm" / "output"
        states.mkdir(parents=True, exist_ok=True)
        now = yaml.safe_load(before)
        then = yaml.safe_load(before)
        for key, (this, that) in models.items():
            now["models"][key]["start"] = this
            then["models"][key]["start"] = that
        (states.parents[1] / "build.yaml").write_text(yaml.safe_dump(then))
        found.read = yaml.safe_dump(now)
        found.config = replace(found.config, dhsvm=replace(
            found.config.dhsvm, start=GivenStates(states, None)))
        return read(origin.again(found))[0]
    before = found.read
    this = {"folder": "../first/out/dhsvm/output", "stamp": "10.01.1971"}
    text = begin(dhsvm=(this, "cold"))
    assert "with this change: models.dhsvm.start: cold. models.dhsvm.start " \
        "is one line there, in the place of folder and stamp, which " \
        "case.yaml has below it. Save before_case.yaml in ../first" in text
    text = begin(dhsvm=(this, "cold"), ef5=(this, "cold"))
    assert "models.dhsvm.start and models.ef5.start are one line each " \
        "there, in the place of folder and stamp, which case.yaml has below " \
        "them." in text
    text = begin(dhsvm=(this, "cold"), ef5=({"folder": "a"}, "cold"))
    assert "models.dhsvm.start is one line there, in the place of folder " \
        "and stamp, which case.yaml has below it. models.ef5.start is one " \
        "line there, in the place of folder, which case.yaml has below it." \
        in text
    # a section that is one in both, and one in the place of a value
    assert "one line" not in begin(dhsvm=(this, {"folder": "../zero"}))
    assert "one line" not in begin(dhsvm=(this, this), ef5=(
        "cold", {"folder": "../zero"}))
    # of what is below it only the lines right below, once each
    assert origin._in_one_line({"a.b": 1, "c": 2}, {
        "a.b.d.x": 3, "a.b.d.y": 4, "a.b.e": 5, "a.bc.f": 6, "c": 2}) == {
        ("d", "e"): ["a.b"]}


def test_what_has_to_come_out(found, tmp_path):
    """Nothing said when a case that was made again is the same one (T19,
    the third reader)."""
    def told(before=()):
        return read(origin._comes_out(found, Path("out"), before))
    text, tables = told()
    out, names = found.folder, (
        "build.sha256", "dhsvm/output/Streamflow.Only",
        "dhsvm/output/Mass.Final.Balance", "ef5/output/discharge.csv")
    assert tables["results"] == [["File", "SHA-256"], *(
        [f"out/{name}", checksum(out / name)] for name in names)]
    lines = (out / "build.sha256").read_text().splitlines()
    assert "Made with the same programs, each of these files comes out as " \
        "it was, byte for byte, and the report says the same but for the " \
        "times of the build and of the runs. The first file is the list of " \
        f"the checksums of all {len(lines)} files that the models read. " \
        "The others are the output that parts 6 and 7 are about." in text
    assert "not in the table" not in text
    assert text.endswith(
        "Another version of a program can make another map, and another "
        "compiler or another processor can round in another way. Where a "
        "checksum is another one, compare the balance in part 6 and the flow "
        "in part 7 with those of the new report. They say how far the two "
        "cases are apart.")
    assert "that the models read, the states at the start among them." in \
        told(["a run"])[0]
    # part 8 has the day on which something was fetched
    for item in found.manifest["sources"].values():
        assert not item["retrieved"]
    item["retrieved"] = "2026-12-30"
    assert "the report says the same but for the times of the build, of " \
        "the downloads and of the runs. The first file" in told()[0]
    item["retrieved"] = ""
    assert tables["results"] == read(origin.again(found))[1]["results"]
    both, found.runs = found.runs, {"dhsvm": found.runs["dhsvm"]}
    text, tables = told()
    assert "The others are the output" in text and len(tables["results"]) == 4
    found.runs = both

    def without(**changes):
        """DHSVM was another one; the files that are left."""
        kept = found.runs["dhsvm"]
        found.runs["dhsvm"] = replace(kept, **changes)
        text, tables = told()
        found.runs["dhsvm"] = kept
        assert ("The other is the output that parts 6 and 7 are about. The "
                "output of DHSVM is not in the table: part 6 does not show "
                "that it is that of a whole run with this input.") in text
        return [row[0] for row in tables["results"][1:]]
    left = ["out/build.sha256", "out/ef5/output/discharge.csv"]
    for change in ({"finished": False}, {"newer": ["INPUT"]},
                   {"wrong": ["a flow below 0"]}):
        assert without(**change) == left
    kept = found.built
    for changed in ({"dhsvm": AsBuilt(3, ("INPUT",)), "ef5": kept["ef5"]},
                    {"ef5": kept["ef5"]}):
        found.built = changed
        assert without() == left
    found.runs["ef5"].finished = False
    text, tables = told()
    assert "that the models read. The output of DHSVM and EF5 is not in the " \
        "table: part 6 does not show" in text and "The others" not in text
    assert [row[0] for row in tables["results"][1:]] == left[:1]
    # a build from before the checksums, and one of no model
    found.built = None
    text, tables = told()
    assert text == "This report cannot say it: build.sha256 is missing. The " \
        "build keeps the checksums of the input there." and not tables
    found.runs = {}
    assert "The build keeps the checksums of the input of a model, and this " \
        "case has no such input." in told()[0]


@pytest.fixture
def after(found, tmp_path):
    """Lets the case begin where a run of DHSVM ended: with ``name`` for the
    folder of the state, which lies ``where`` in that of its case. Returns
    the text of part 10 and the commands of the run before."""
    alone = found.read

    def said(name, output, where="dhsvm/output", **then):
        case = tmp_path / "first" / "out"
        states = case / where
        states.mkdir(parents=True, exist_ok=True)
        data = yaml.safe_load(alone)
        data["case"]["output_dir"] = output
        data["models"]["dhsvm"] |= then
        (case / "build.yaml").write_text(yaml.safe_dump(data))
        found.config = replace(found.config, dhsvm=replace(
            found.config.dhsvm, start=GivenStates(states, None)))
        data = yaml.safe_load(alone)
        data["models"]["dhsvm"]["start"] = {"folder": name}
        found.read = yaml.safe_dump(data)
        made = "".join(origin.again(found))
        return read(made)[0], pasted(made)[0].splitlines()
    return said


SEEN = ", seen from the folder of case.yaml. It looks for its files from " \
    "there, so valley.txt has to be there too, as a copy or a link. "


@pytest.mark.parametrize("name, output, there", [
    ("../first/out/dhsvm/output", "./out", f"in ../first{SEEN}"),
    ("../a/b/dhsvm/output", "a/b", f"in ..{SEEN}"),
    ("out/dhsvm/output", "out", "beside case.yaml. "),
    ("cases/one/out/dhsvm/output", "out", f"in cases/one{SEEN}"),
    ("../runs/one/dhsvm/output", "../runs/one", "beside case.yaml. "),
    ("~/a/out/dhsvm/output", "out", "in ~/a. It looks for its files from ")])
def test_where_the_configuration_of_the_run_before_has_to_lie(
        after, name, output, there):
    text, commands = after(name, output)
    assert f"Save before_case.yaml {there}" in text
    assert "The commands, in the folder of before_case.yaml and in this " \
        "order: forktail build before_case.yaml" in text
    assert commands[-1] == "cd -"
    assert "in a folder of its own" not in text and "mv would" not in text


@pytest.mark.parametrize("name, output, there, last", [
    # in the folder of this case, in that of the other one, and out of it
    ("warm/dhsvm/output", "out", "beside case.yaml. ", "mv out warm"),
    ("../first/spinup/dhsvm/output", "./out", f"in ../first{SEEN}",
     "mv out spinup"),
    ("../warm/dhsvm/output", "out", f"in ..{SEEN}", "mv out warm"),
    ("../../a/warm/dhsvm/output", "out", f"in ../../a{SEEN}", "mv out warm"),
    # a folder of folders stays where the new name has it too
    ("runs/b/dhsvm/output", "runs/a", "beside case.yaml. ",
     "mv runs/a runs/b"),
    ("../x/runs/b/dhsvm/output", "runs/a", f"in ../x{SEEN}",
     "mv runs/a runs/b"),
    ("warm/dhsvm/output", "runs/a", "beside case.yaml. ", "mv runs/a warm"),
    ("old/b/dhsvm/output", "runs/a", f"in old{SEEN}", "mv runs/a b"),
    ("~/b/dhsvm/output", "a", "in ~. It looks for its files from there",
     "mv a b"),
    ("my runs/b/dhsvm/output", "my runs/a", "beside case.yaml. ",
     "mv 'my runs/a' 'my runs/b'")])
def test_an_output_that_has_another_name_now(after, name, output, there,
                                             last):
    """A build writes into no folder that is there, so who runs a case twice
    in one place gives the first output another name. The commands left the
    old one, and the second build found no state (review of #79)."""
    text, commands = after(name, output)
    assert f"Save before_case.yaml {there}" in text
    assert "The commands, in the folder of before_case.yaml and in this " \
        "order. The last one gives the output the name under which " \
        "case.yaml looks for it: forktail build before_case.yaml" in text
    assert commands[-2:] == ["cd -", last]
    # who does it a second time has that one too (review of #86)
    assert f"If there is a folder {shlex.split(last)[-1]} already, from an " \
        "earlier time, move it away as well: mv would put the new output " \
        "into it, and case.yaml would start from the old state. The " \
        "commands, in the folder of" in text


@pytest.mark.parametrize("name, output, where, left, now", [
    ("/data/Jane Doe/a/out/dhsvm/output", "out", "dhsvm/output",
     "out/dhsvm/output", "\N{HORIZONTAL ELLIPSIS}/output"),
    ("../a/out/dhsvm/output", "/data/Jane Doe/a/out", "dhsvm/output",
     "\N{HORIZONTAL ELLIPSIS}/out/dhsvm/output", "../a/out/dhsvm/output"),
    ("/data/Jane Doe/out/dhsvm/output", "/data/Jane Doe/out", "dhsvm/output",
     "\N{HORIZONTAL ELLIPSIS}/out/dhsvm/output",
     "\N{HORIZONTAL ELLIPSIS}/output"),
    # the folder of the run before can have the name of a user
    ("../anna/out/dhsvm/output", "out", "dhsvm/output", "out/dhsvm/output",
     "../~/out/dhsvm/output"),
    # the state was put elsewhere in the folder of its case
    ("../first/out/states", "out", "states", "out/dhsvm/output",
     "../first/out/states"),
    ("../first/out", "out", ".", "out/dhsvm/output", "../first/out"),
    ("../first/out/dhsvm/end", "out", "dhsvm/end", "out/dhsvm/output",
     "../first/out/dhsvm/end"),
    ("../first/dhsvm/output", "dhsvm", "output", "dhsvm/dhsvm/output",
     "../first/dhsvm/output"),
    # what the names do not say
    ("../a/b/out/dhsvm/output", "../out", "dhsvm/output",
     "../out/dhsvm/output", "../a/b/out/dhsvm/output"),
    ("../dhsvm/output", "a/b", "dhsvm/output", "a/b/dhsvm/output",
     "../dhsvm/output"),
    ("dhsvm/output", "out", "dhsvm/output", "out/dhsvm/output",
     "dhsvm/output"),
    ("~/dhsvm/output", "out", "dhsvm/output", "out/dhsvm/output",
     "~/dhsvm/output"),
    ("output", "out", "dhsvm/output", "out/dhsvm/output", "output"),
    ("../first/dhsvm/output", ".", "dhsvm/output", "./dhsvm/output",
     "../first/dhsvm/output"),
    # no folder can be moved into the place of the one that it lies in
    ("../a/dhsvm/output", "a/b", "dhsvm/output", "a/b/dhsvm/output",
     "../a/dhsvm/output")])
def test_a_state_that_is_not_where_the_commands_leave_it(
        found, after, name, output, where, left, now):
    """Somebody has to write its place into the configuration then."""
    found.clean = Paths({}, ["anna"])
    text, commands = after(name, output, where)
    assert "Save before_case.yaml in a folder of its own. It looks for its " \
        "files from there, so valley.txt has to be there too, as a copy or " \
        f"a link. The commands leave the state in {left}, seen from that " \
        "folder. " \
        f"case.yaml looks for it in {now}, so write the place where it is " \
        "now into case.yaml, as models.dhsvm.start.folder. The commands, in " \
        "the folder of before_case.yaml and in this order: " in text
    assert commands[-1] == "cd -"
    assert "Jane" not in text and "anna" not in text


def test_a_run_before_that_starts_from_a_state_too(after):
    """The page tells the last one alone, and has to say what it lacks
    (review of #79)."""
    name = "../first/out/dhsvm/output"
    assert "That run starts from" not in after(name, "out", start="cold")[0]
    assert "That run starts from" not in after(name, "out")[0]
    zero = {"folder": "../zero/out/dhsvm/output", "stamp": "10.01.2015"}
    text, commands = after(name, "out", start=zero)
    assert "as a copy or a link. That run starts from a state too, the one " \
        "in ../zero/out/dhsvm/output, seen from the folder of " \
        "before_case.yaml. This page does not tell how to make that one. " \
        "The commands, in the folder of" in text
    assert "zero" not in "".join(commands)
    text, _ = after(name, "out", start={"folder": "/data/Jane Doe/a/output"})
    assert "the one in \N{HORIZONTAL ELLIPSIS}/output. This page does" in text


def test_a_run_before_that_starts_from_two_states(after, found, tmp_path):
    after("../first/out/dhsvm/output", "out")
    kept = tmp_path / "first" / "out" / "build.yaml"
    then = yaml.safe_load(kept.read_text())
    for key, part in (("dhsvm", "output"), ("ef5", "states")):
        then["models"][key]["start"] = {
            "folder": f"../zero/out/{key}/{part}"}
    kept.write_text(yaml.safe_dump(then))
    text = read(origin.again(found))[0]
    assert "That run starts from states too, those in ../zero/out/dhsvm/" \
        "output and ../zero/out/ef5/states, seen from the folder of " \
        "before_case.yaml. This page does not tell how to make these. The " \
        "commands" in text


def test_two_models_that_start_from_one_run_or_from_two(found, tmp_path):
    def begin(key, folder):
        part = {"dhsvm": "output", "ef5": "states"}[key]
        states = tmp_path / folder / key / part
        states.mkdir(parents=True)
        (tmp_path / folder / "build.yaml").write_text(found.read)
        found.config = replace(found.config, **{key: replace(
            getattr(found.config, key), start=GivenStates(states, None))})
        data = yaml.safe_load(found.read)
        data["models"][key]["start"] = {"folder": f"../{folder}/{key}/{part}"}
        return data
    data = begin("dhsvm", "one/out")
    data["models"]["ef5"] = begin("ef5", "one/out")["models"]["ef5"]
    before, found.read = found.read, yaml.safe_dump(data)
    text = read(origin.again(found))[0]
    assert "DHSVM and EF5 start from the states that another run left at " \
        "its end, in ../one/out/dhsvm/output and ../one/out/ef5/states. " \
        "That run comes first." in text
    assert "Save before_case.yaml in ../one, seen" in text
    first, *_ = made = pasted(origin.again(found))
    assert len(made) == 3 and first == (
        "forktail build before_case.yaml\ncd out/dhsvm\nDHSVM INPUT\n"
        "cd -\ncd out/ef5\nef5 control.txt > ef5.log\ncd -")
    # both were in the output that has another name now
    names = {key: data["models"][key]["start"]["folder"] for key
             in ("dhsvm", "ef5")}
    for key, name in names.items():
        data["models"][key]["start"]["folder"] = name.replace("out", "warm",
                                                              1)
    found.read = yaml.safe_dump(data)
    assert pasted(origin.again(found))[0] == f"{first}\nmv out warm"
    assert "case.yaml would start from the old states. The commands" in \
        read(origin.again(found))[0]
    # and one of them was put elsewhere
    data["models"]["dhsvm"]["start"]["folder"] = names["dhsvm"]
    found.read = yaml.safe_dump(data)
    text = read(origin.again(found))[0]
    assert "Save before_case.yaml in a folder of its own. " in text and (
        "The commands leave the states in out/dhsvm/output and "
        "out/ef5/states, seen from that folder. case.yaml looks for them in "
        "../one/out/dhsvm/output and ../one/warm/ef5/states, so write the "
        "places where they are now into case.yaml, as "
        "models.dhsvm.start.folder and models.ef5.start.folder. The commands"
        ) in text
    assert pasted(origin.again(found))[0] == first
    # each from a run of its own
    found.read = before
    data["models"]["ef5"] = begin("ef5", "two/out")["models"]["ef5"]
    found.read = yaml.safe_dump(data)
    text = read(origin.again(found))[0]
    assert text.count("That run comes first.") == 2
    assert "EF5 starts from the state that another run left at its end, in " \
        "../two/out/ef5/states." in text
    first, second, *_ = made = pasted(origin.again(found))
    assert len(made) == 4
    assert "ef5" not in first and "dhsvm" not in second


def test_how_the_run_before_was_another_one(found, tmp_path):
    states = tmp_path / "Jane Doe" / "first" / "out" / "dhsvm" / "output"
    states.mkdir(parents=True)
    found.config = replace(found.config, dhsvm=replace(
        found.config.dhsvm, start=GivenStates(states, None)))
    data = yaml.safe_load(found.read)
    data["models"]["dhsvm"]["start"] = {"folder": str(states)}
    found.read = yaml.safe_dump(data)
    then = yaml.safe_load(found.read)
    del then["vegetation"], then["models"]["dhsvm"]["start"]
    then["case"]["output_dir"] = str(tmp_path / "Jane Doe" / "first out")
    then["models"]["dhsvm"]["start"] = "warm"
    then |= {"later": 1, "nothing": None}
    kept = states.parents[1] / "build.yaml"
    kept.write_text(yaml.safe_dump(then))
    text = read(origin.again(found))[0]
    said = "Its configuration, called before_case.yaml here, is the one at " \
        "the end of this part with these changes: "
    assert said in text and "Jane" not in text
    assert "case.output_dir: \N{HORIZONTAL ELLIPSIS}/first out; " in text
    assert "later: 1; models.dhsvm.start: warm; nothing: None; " \
        "no vegetation. " in text
    assert "cd \N{HORIZONTAL ELLIPSIS}/'first out/dhsvm'" in \
        pasted(origin.again(found))[0]
    alone = yaml.safe_load(found.read)
    alone["models"]["dhsvm"]["start"] = "cold"
    kept.write_text(yaml.safe_dump(alone))
    made = "".join(origin.again(found))
    assert "with this change: <code>models.dhsvm.start: cold</code>." in made
    # with none of this case there is nothing to set it beside
    data, found.read = found.read, None
    text = read(origin.again(found))[0]
    assert "That run comes first." in text and "before_case" not in text
    assert "The one that the build read was not kept." in text
    found.read = data
    # one that lies farther up belongs to something else
    kept.rename(tmp_path / "Jane Doe" / "first" / "build.yaml")
    assert "no configuration was found there" in \
        read(origin.again(found))[0]


def test_the_configuration_that_is_shown_is_the_one_of_the_build(found):
    found.now = found.read.replace("camp_branch", "another_name")
    text = "".join(origin.again(found))
    assert "camp_branch" in text and "another_name" not in text
    assert "The configuration was changed since" not in text
    found.read = None
    assert "The one that the build read was not kept." in \
        "".join(origin.again(found))


def test_the_configuration_is_one_block_to_copy(found):
    """Its section `report` was a block of its own, and easy to miss. No
    build reads it, so it is the one of now."""
    found.read += "report:\n  leave_out_days: 77\n"
    found.now = found.read.replace("77", "78")
    shown = yaml.safe_load(pasted(origin.again(found))[-1])
    assert list(shown)[-1] == "report"
    assert shown["report"] == {"leave_out_days": 78}
    assert shown["models"] == yaml.safe_load(found.read)["models"]
    said = "The last section, report, is as it is now: no build reads it."
    assert said in read(origin.again(found))[0]
    found.now = found.read.partition("report:\n")[0]
    assert said not in read(origin.again(found))[0]
    assert "report" not in yaml.safe_load(pasted(origin.again(found))[-1])


def test_how_the_files_were_made(found):
    """A reader has the names and the checksums of the files, and not what
    made them. Only the user knows it."""
    assert "How they were made the configuration does not say " \
        "(report.preparation)." in read(origin.again(found))[0]
    assert "<blockquote>" not in "".join(origin.again(found))

    def quoted(text):
        found.config = replace(found.config, report=replace(
            found.config.report, preparation=text))
        made = "".join(origin.again(found))
        assert "does not say (report.preparation)" not in made
        return re.search(
            r"How they were made, in the words of the user "
            r"\(report.preparation\):</p>\s*<blockquote>(.*?)</blockquote>",
            made, re.S)[1]
    assert quoted("make.py in /home/me/tools writes\nthem & more\n") == \
        "<p>make.py in \N{HORIZONTAL ELLIPSIS}/tools writes them &amp; " \
        "more</p>"
    # paragraphs, and lines to be copied, which stay as they are
    assert quoted("""\
One script makes
  all of it:


    git clone there
      and here

    make > ~/log

It takes an hour.""") == (
        "<p>One script makes all of it:</p><pre>git clone there\n  and here"
        "</pre><pre>make &gt; ~/log</pre><p>It takes an hour.</p>")
    # empty lines around it are no paragraphs, a command can come first, and
    # one line farther in makes none
    assert quoted("\n\n  make\n    it\n\n") == "<pre>make\n  it</pre>"
    assert quoted("  One script\nmakes it") == "<p>One script makes it</p>"


def test_a_text_of_several_lines_in_the_configuration(found):
    """Between quotes it has an empty line for each end of a line, and a
    command in it cannot be read."""
    text = "One script makes all:\n\n    make it\n    and it\n\nThat is all."
    found.now = found.read + yaml.safe_dump({"report": {"preparation": text}})
    shown = pasted(origin.again(found))[-1]
    assert yaml.safe_load(shown)["report"]["preparation"] == text
    assert shown.endswith("""\
report:
  preparation: |-
    One script makes all:

        make it
        and it

    That is all.""")


@pytest.mark.parametrize("known, said", [
    ({"changed": False, "public": True}, "{} at 0123456, 0.1"),
    ({"changed": True, "public": True},
     "{} at 0123456 and changes that are in no commit, 0.1"),
    # a case from before the manifest had the last one
    ({"changed": False}, "{} at 0123456, 0.1"),
    # the package is that of PyPI
    ({"id": "v0.10.12", "changed": False, "public": True},
     "{} at v0.10.12, 0.1"),
    ({"changed": False, "public": False},
     "commit 0123456, 0.1. It is not known to be in {}: it can be one of a "
     "fork, or somebody's own"),
    ({"changed": True, "public": False},
     "commit 0123456 and changes that are in no commit, 0.1. It is not known "
     "to be in {}: it can be one of a fork, or somebody's own"),
    (None, "{}, 0.1. manifest.json does not name the commit")])
def test_from_which_commit_the_case_is(found, known, said):
    """The number of a version that is not out yet holds for many. And who
    looks for a commit where it is not has lost it (review of #79)."""
    found.manifest["software"] |= {
        "forktail": "0.1", "forktail_commit": known and {
            "id": "0123456789" * 4, **known}}
    rows = dict(read(origin.again(found))[1]["software"][1:])
    assert rows["forktail"] == said.format(
        "https://github.com/waveletswave/forktail")
    assert "forktail_commit" not in rows
    # a case from before the manifest had it
    if known is None:
        del found.manifest["software"]["forktail_commit"]
        assert dict(read(origin.again(found))[1]["software"][1:]) == rows


def test_a_case_from_before_the_package_was_called_forktail(found, tmp_path):
    """It was casewright until January 1, 2027. Who makes such a case again
    takes the package at the commit of the case, where the command has the
    old name. The code there knows its repository by the old address alone,
    and would say of a clone from the new one that its commit is not known to
    be public (review of #103)."""
    states = tmp_path / "first" / "out" / "dhsvm" / "output"
    states.mkdir(parents=True)
    (states.parents[1] / "build.yaml").write_text(found.read)
    found.config = replace(found.config, dhsvm=replace(
        found.config.dhsvm, start=GivenStates(states, None)))
    now = read(origin.again(found))[1]["software"]
    there = "https://github.com/waveletswave/DHSVM_Stream_Toolkit_ThatWorks"
    made_by = {"id": "0123456789" * 4, "changed": False, "public": True}
    found.manifest["software"] = {
        "casewright": "0.1", "casewright_commit": made_by,
        **{name: number for name, number
           in found.manifest["software"].items()
           if not name.startswith("forktail")}}
    then = read(origin.again(found))[1]["software"]
    assert then[1] == ["casewright, as Forktail was called then",
                       f"{there} at 0123456, 0.1"]
    assert then[2:] == now[2:]
    first, second, _ = pasted(origin.again(found))
    assert first.startswith("casewright build before_case.yaml\n")
    assert second.startswith("casewright build case.yaml\n")
    assert second.endswith("\ncasewright report case.yaml")
    assert "forktail" not in first + second
    made_by["public"] = False
    assert read(origin.again(found))[1]["software"][1:] == [
        [then[1][0], "commit 0123456, 0.1. It is not known to be in "
         f"{there}: it can be one of a fork, or somebody's own"], *now[2:]]
    del found.manifest["software"]["casewright_commit"]
    assert read(origin.again(found))[1]["software"][1:] == [
        [then[1][0], f"{there}, 0.1. manifest.json does not name the commit"],
        *now[2:]]


def test_a_program_that_is_no_package_is_named_too(found):
    """GRASS draws the channels of some cases, and no row of the packages
    tells its version."""
    assert "GRASS" not in dict(read(origin.again(found))[1]["software"][1:])
    found.manifest["other_software"] = {"GRASS": "8.3.2"}
    assert dict(read(origin.again(found))[1]["software"][1:])["GRASS"] == \
        "8.3.2"


def test_the_wader_that_was_asked(found):
    rules = tuple(Rule(name, "", "pass", "", ()) for name in RULES)
    found.answer = Answer("0.1.0.dev0", Path("INPUT"), {}, rules, 0.0)

    def said():
        return dict(read(origin.again(found))[1]["software"][1:])[
            "wader, whose answer is in part 5"]
    begin = "https://github.com/waveletswave/wader, 0.1.0.dev0. The " \
        "answer does not name the commit; its rules have "
    # which is not that they are the same rules (review of #79)
    assert said() == begin + "the numbers of the 40 at commit ca3fdf2"
    new = replace(rules[0], id="DHSVM-X-001")
    for others in (rules[1:], (*rules, new), (*rules[1:], new)):
        found.answer = replace(found.answer, rules=others)
        assert said() == begin + \
            "other numbers than the 40 at commit ca3fdf2"


def test_the_rules_are_those_of_the_wader_that_the_acceptance_takes():
    setup = Path(__file__).parents[1].joinpath(
        "scripts", "diagnostics", "chiwawa_ef5", "setup.sh").read_text()
    assert f"\nWADER_COMMIT={KNOWN_AT}" in setup


def test_what_holds_for_this_case_alone_is_said_of_it(found):
    """Shading, snow, more than one model, warnings of the build."""
    text = read(origin.limits(found))[0]
    said = ("What terrain shading does (slope, aspect and shadows).",
            "What snow does to the flow of EF5.",
            "Which of the models is right.")
    assert all(line in text for line in said)
    config = found.config
    found.config = replace(config, ef5=replace(config.ef5, snow="a model"))
    text = read(origin.limits(found))[0]
    assert [line for line in said if line not in text] == [said[1]]
    found.config = config
    found.entries = [replace(item, value="TRUE") if item.key == "Shading"
                     else item for item in found.entries]
    del found.runs["ef5"]
    text = read(origin.limits(found))[0]
    assert not [line for line in said if line in text]
    found.said = ["wrote a note: that is none", "note: the soil is thin"]
    text = read(origin.limits(found))[0]
    assert "What the build warned of The soil is thin" in text
    assert "that is none" not in text
    found.said = ["wrote it"]
    assert read(origin.limits(found))[0].endswith("warned of Nothing.")
    found.said = None
    assert "That was not kept, build.txt is missing." in \
        read(origin.limits(found))[0]


# ---------------------------- the first page ---------------------------
def test_how_many_warnings_the_first_page_tells(found):
    for said, line in (
            (None, "What the build warned of was not kept, build.txt is "
             "missing."),
            (["wrote it"], "The build warned of nothing."),
            (["note: a", "note: b"],
             "The build warned of 2 things: part 11.")):
        found.said = said
        assert line in read(whole.short(found, []))[0]


def test_the_flow_of_a_run_that_ended_early_is_no_sum(found):
    area = float(found.case.network.outlets.drainage_area.max())
    millimetres = f"{1000 * WAVE.sum() / area:,.0f} mm"
    assert f"The flow at the outlet is {millimetres} with DHSVM and " \
        f"{millimetres} with EF5." in whole._result(found)
    found.runs["dhsvm"].finished = False
    assert whole._result(found).endswith(
        f"The flow at the outlet is {millimetres} with EF5.")


def test_the_time_of_a_case_is_on_the_clock_of_the_report(found):
    said = "It covers the time from 2016-05-31 19:00 to 2016-06-01 19:00 in " \
        "steps of 1 h."
    assert whole._what(found).endswith(said)
    del found.runs["dhsvm"]                 # then it is that of the weather
    assert "from 2016-06-01 00:00 to 2016-06-02 00:00" in whole._what(found)


@pytest.mark.parametrize("zone, north, latitude, longitude, ends", [
    # the middle meridian of a zone of UTM is at 500 km
    (32617, 3900000, 35.2, 81, "NW"), (32719, 6300000, 33.4, 69, "SW"),
    (32633, 6300000, 56.8, 15, "NE")])
def test_where_the_basin_lies(found, zone, north, latitude, longitude, ends):
    grid = found.case.grid
    found.case.grid = replace(grid, crs=CRS.from_epsg(zone), north=north,
                              west=500000 - grid.cols * grid.dx / 2)
    said = whole._where(found.case).split(", ")
    for text, degrees, end in zip(said, (latitude, longitude), ends):
        value, there = text.split("\N{DEGREE SIGN} ")
        assert float(value) == pytest.approx(degrees, abs=0.1)
        assert there == end


@pytest.mark.parametrize("words, said", [
    ([PASSED] * 3, "Nothing that was looked at is out of order: 3 checks "
     "passed."),
    ([PASSED, OPEN], "Nothing that was looked at is out of order: 1 check "
     "passed. 1 check was not done."),
    ([OPEN, FAILED, OPEN, PASSED], "1 of 4 checks is not passed. 2 checks "
     "were not done."),
    ([FAILED, FAILED], "2 of 2 checks are not passed.")])
def test_what_the_checks_come_to(found, words, said):
    made = [Check(f"what {n}", "", "", word, "runs")
            for n, word in enumerate(words)]
    assert whole.verdict(made) == said
    rows = read(whole.short(found, made))[1]["checks"][1:]
    order = [FAILED, OPEN, PASSED]
    assert [row[3] for row in rows] == sorted(words, key=order.index)
