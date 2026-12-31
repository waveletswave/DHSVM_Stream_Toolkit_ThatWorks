"""What the report says of the area at which channels begin
(casewright/report/heads.py), and the chart of it (figures.drops)."""

import csv
import math
import re
import xml.etree.ElementTree as ElementTree
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
import yaml
from report_case import build
from test_report_whole import Page
from test_routing import both_engines, configuration, needs_grass

from casewright import constant_drop
from casewright.config import load_config
from casewright.constant_drop import DropTest, Drops, divide
from casewright.report import figures, heads, land
from casewright.report.checks import OPEN, PASSED, _heads
from casewright.report.look import look
from casewright.terrain import terrain_case

SQUARE = "km\N{SUPERSCRIPT TWO}"
RECORD = Path(__file__).parents[1] / "docs" / "audit" \
    / "constant_drop_2026_12_31"


def seen(folder, **routing):
    """The part of a report that is asked for here, of Camp Branch."""
    case, _ = terrain_case(load_config(configuration(folder, **routing)))
    return SimpleNamespace(case=case, drops=constant_drop.of_case(case))


@pytest.fixture(scope="module")
def camp_branch(tmp_path_factory):
    return seen(tmp_path_factory.mktemp("camp_branch"))


def with_t(area, t, ones=200, others=80, mean=100.0):
    """A test of an area, km2, that comes to this t. The streams of order 1
    drop ``mean`` m in the mean."""
    first, higher = (10 * (parts - parts.mean()) for parts in (
        np.resize([-1.0, 1.0], ones), np.resize([-1.0, 1.0], others)))
    apart = t * DropTest(0, first, higher).chance / 2
    return DropTest(area * 1e6, mean + first, mean - apart + higher)


def other(found, own, ts, begins=0.01):
    """The same case with another result: the test of its own channels, and
    t for the areas from ``begins`` km2 on."""
    others = [with_t(area / 1e6, t) for area, t in zip(
        constant_drop.areas(begins * 1e6, 1e12), ts)]
    return SimpleNamespace(case=found.case, drops=Drops(own, tuple(
        others), divide([test.passes for test in others])))


def read(found):
    """The part as a reader sees it: its text and its tables."""
    page = Page('<h2 id="it"></h2>' + "".join(heads.part(found)))
    return page.text("it"), page.tables


def recorded(name):
    """The rows of a table of the record."""
    with open(RECORD / name, encoding="utf-8", newline="") as file:
        return list(csv.DictReader(file))


def drawn(svg):
    """The elements of a figure, by name."""
    made = {}
    for item in ElementTree.fromstring(svg).iter():
        made.setdefault(item.tag, []).append(item)
    return made


# ------------------------------- the check -----------------------------
def test_a_pass_that_says_little(camp_branch):
    check = _heads(camp_branch)
    assert check.word == PASSED and check.part == "network"
    assert check.found == (
        f"|t| 1.40 at 0.0475715 {SQUARE}, from 20 and 8 streams, which says "
        f"little. Suggested: not less than 0.01 {SQUARE}")
    assert check.limit == \
        "|t| below 2: streams of order 1 drop about as far as others"


def test_an_area_that_does_not_pass(tmp_path):
    """The test knows the heights alone, so whether the area is a mistake is
    for somebody to say who has a map of the streams."""
    check = _heads(seen(tmp_path, channel_area_m2=7000))
    assert check.word == OPEN
    assert check.found == (
        f"|t| 3.60 at 0.007 {SQUARE}, from 149 and 37 streams, so this area "
        f"does not pass. Suggested: not less than 0.01 {SQUARE}. Somebody "
        "has to say whether a map of the streams agrees")


@pytest.mark.parametrize("own, ts, word, said", [
    (with_t(0.05, -1.9), [-3, -1], PASSED, "from 200 and 80 streams. "
     f"Suggested: not less than 0.015 {SQUARE}"),
    # that a pass says little hangs on the drops, not on the streams alone
    (with_t(0.05, -1.9, 9, 6, 5.0), [-3, -1], PASSED,
     "from 9 and 6 streams, which says little. Suggested"),
    (with_t(0.05, -1.9, 2960, 410, 0.9), [-3, -1], PASSED,
     "from 2,960 and 410 streams, which says little. Suggested"),
    (with_t(0.05, -1.9, 9, 6, 500.0), [-3, -1], PASSED,
     "from 9 and 6 streams. Suggested"),
    (with_t(0.05, 2.1, 9, 6, 5.0), [-3, -1], OPEN,
     f"|t| 2.10 at 0.05 {SQUARE}, from 9 and 6 streams, so this area does "
     f"not pass. Suggested: another one, not less than 0.015 {SQUARE}. "
     "Somebody has to"),
    (with_t(0.005, 2.1), [-3], OPEN,
     f"Suggested: more than 0.01 {SQUARE}. Somebody has to say whether a map "
     "of the streams agrees"),
    (with_t(0.05, -1.9), [-3, -1, -2.5], PASSED,
     f"Suggested: more than 0.02 {SQUARE}"),
    (with_t(0.05, -1.9), [-1, 1], PASSED,
     f"Suggested: any from 0.01 {SQUARE} on"),
    (with_t(0.05, -1.9), [], PASSED, "No area leaves 5 of each"),
    (with_t(0.05, 0, 12, 4), [-3], OPEN,
     f"12 streams of order 1 and 4 of higher orders at 0.05 {SQUARE}, and "
     f"this report asks for 5 of each. Suggested: more than 0.01 {SQUARE}"),
    (with_t(0.05, 0, 1, 1), [], OPEN,
     "1 stream of order 1 and 1 of higher orders at")])
def test_what_is_found(camp_branch, own, ts, word, said):
    check = _heads(other(camp_branch, own, ts))
    assert check.word == word and said in check.found
    assert ("a map" in check.found) == ("does not pass" in check.found)


@pytest.mark.parametrize("own, ts, said", [
    # an area that passes, and is smaller than what is suggested
    (with_t(0.01, -1.9), [-1.9, -3, -4, 1, 1],
     f"not less than 0.03 {SQUARE}, though this area passes too"),
    (with_t(0.015, -1), [-3, -1, -2.2],
     f"more than 0.02 {SQUARE}, though this area passes too"),
    (with_t(0.02, -1.9), [-3, -4, -1.9],       # just the least one
     f"not less than 0.02 {SQUARE}"),
    (with_t(0.005, 1), [1, 1],
     f"any from 0.01 {SQUARE} on, though this area passes too"),
    # and one that fails, and is not
    (with_t(0.04, -3), [-3, 1, 1, 1],
     f"another one, not less than 0.015 {SQUARE}. Somebody"),
    (with_t(0.04, -3), [-3, -3],
     f"another one, more than 0.015 {SQUARE}. Somebody"),
    (with_t(0.04, -3), [1, 1],
     f"any other from 0.01 {SQUARE} on. Somebody"),
    (with_t(0.005, -3), [1, 1], f"any from 0.01 {SQUARE} on. Somebody")])
def test_an_area_at_odds_with_what_is_suggested(camp_branch, own, ts, said):
    """The first page does not look as if it had not seen it."""
    check = _heads(other(camp_branch, own, ts))
    rest = check.found.partition(". Suggested: ")[2]
    assert rest == said or (check.word == OPEN and rest.startswith(
        said + " has to say"))


@needs_grass
def test_the_channels_of_grass(tmp_path):
    """They begin by an accumulation that the case does not keep."""
    check = _heads(seen(tmp_path, engine="grass"))
    assert check.word == OPEN
    assert check.found == (
        f"13 streams of order 1 and 2 of higher orders at 0.0475715 {SQUARE}"
        ", and this report asks for 5 of each. No other area can be tried, "
        "part 3 says why")


def test_t_shows_on_which_side_of_the_limit_it_is():
    assert [heads.said(t) for t in (
        -1.4049, 2.093, 1.994, 1.996, -1.99996, 2.0, 2.004, -2.0000004,
        1.9999999999, 0.001, -0.001, math.inf)] == [
        "-1.40", "2.09", "1.99", "1.996", "-1.99996", "2.00", "2.00",
        "-2.00", "2.00000000", "0.00", "0.00", "inf"]


# -------------------------------- the part -----------------------------
def test_what_it_says_of_camp_branch(camp_branch):
    text, tables = read(camp_branch)
    assert (
        f"The channels of this case begin at 0.0475715 {SQUARE} and make 20 "
        "streams of order 1, which drop 76.7 m in the mean, and 8 of higher "
        "orders, which drop 113.1 m, without the one that leaves the basin. "
        "The two means are 36.4 m apart, and chance alone explains a "
        "difference of up to 51.8 m here: |t| is 1.40, and below 2 the test "
        "is passed. So the test has nothing against this area. That says "
        "little: a difference of more than half of what the streams of order "
        "1 drop would have passed as well.") in text
    assert (
        "The same for other areas, from 5 cells on, as long as each of the "
        "two groups has 5 streams:") in text
    assert (
        f"This report suggests 0.01 {SQUARE} or more. From there on every "
        f"area that was tried passes but 0.02 {SQUARE}, and below it none "
        "does. The suggestion follows a rule of this report: it parts best "
        "the areas that fail from those that pass. The papers, and TauDEM, "
        "the program of their first author, take the smallest area that "
        f"passes: here 0.01 {SQUARE}. The test names no upper end: 0.05 "
        f"{SQUARE} is only the largest area of the table that leaves 5 "
        "streams of each group.") in text
    assert "on the elevation map with its pits filled" in text
    assert "changes nothing" in text
    head, *rows = tables["drops"]
    assert head[0] == f"Channels begin at, {SQUARE}"
    assert [row[0] for row in rows] == [
        "0.005", "0.007", "0.01", "0.015", "0.02", "0.03",
        "0.0475715 (this case)", "0.05"]
    assert rows[0] == ["0.005", "223", "61", "49.3", "74.8", "-4.00", "no"]
    assert rows[6] == ["0.0475715 (this case)", "20", "8", "76.7", "113.1",
                       "-1.40", "yes"]


def test_a_round_area_stands_once_in_the_table(tmp_path):
    found = seen(tmp_path, channel_area_m2=20000)
    text, tables = read(found)
    rows = tables["drops"][1:]
    assert [row[0] for row in rows].count("0.02 (this case)") == 1
    assert len(rows) == 7 and "0.02" not in [row[0] for row in rows]
    # it is one of the few on the wrong side
    assert (
        "So this area does not pass. The streams of order 1 drop less than "
        "the others, which can mean that channels begin too high on the "
        "slopes.") in text
    assert "The area of this case is no smaller and fails all the same." \
        in text


RULE = ("The suggestion follows a rule of this report: it parts best the "
        "areas that fail from those that pass. The papers, and TauDEM, the "
        "program of their first author, take the smallest area that passes: "
        "here {} " + SQUARE + ". The test names no upper end: {} " + SQUARE
        + " is only the largest area of the table that leaves 5 streams of "
        "each group.")


@pytest.mark.parametrize("own, ts, said, not_said", [
    (with_t(0.05, -1), [-3, -1.9, -2.5, 1, 1],
     f"This report suggests 0.03 {SQUARE} or more. From there on every area "
     f"that was tried passes, and below it only 0.015 {SQUARE} does. "
     + RULE.format("0.015", "0.05"), "all the same"),
    (with_t(0.1, -1), [-1.9, -1.9, -2.5, -3, -4, 1, 1],
     f"and below it only 0.01 and 0.015 {SQUARE} do. The suggestion",
     " does."),
    (with_t(0.015, -1), [-3, -1, 1],    # that of the case is just this one
     f"This report suggests 0.015 {SQUARE} or more. From there on every area "
     "that was tried passes, and below it none does. "
     + RULE.format("0.015", "0.02"), "all the same"),
    (with_t(0.015, -1.9), [-3, -1.9, -2.5, 1, 1],
     f"below it only 0.015 {SQUARE} does. The area of this case is smaller "
     "and passes all the same. " + RULE.format("0.015", "0.05"), "fails"),
    # that of the case is in the table, so it can be the smallest there
    (with_t(0.008, -1), [-3, -1.9, -2.5, 1, 1],
     "passes all the same. " + RULE.format("0.008", "0.05"), "fails all"),
    (with_t(0.008, -1), [-3, -2.5],
     "tried none passes. The area of this case is smaller and passes all "
     "the same. " + RULE.format("0.008", "0.015"), "fails all"),
    (with_t(0.008, 1, 12, 4), [-3, -1.9, -2.5, 1, 1],
     f"below it only 0.015 {SQUARE} does. " + RULE.format("0.015", "0.05"),
     "all the same"),
    (with_t(0.01, -3), [-3, -1.9, -2.5, 1, 1],
     f"below it only 0.015 {SQUARE} does. The suggestion", "all the same"),
    (with_t(0.04, 2.2), [-3, -4, 1, 1, 3, 1, 3, 1],
     f"every area that was tried passes but 0.05 and 0.1 {SQUARE}, and below "
     "it none does. The area of this case is no smaller and fails all the "
     "same.", "drop less than the others, which"),
    (with_t(0.01, -3), [-3, -4, -2.2],
     f"This report suggests more than 0.02 {SQUARE}. Of the areas that were "
     f"tried none passes. The test names no upper end: 0.02 {SQUARE} is only",
     "The papers"),
    (with_t(0.015, -1), [-3, -1, -2.2],
     f"tried only 0.015 {SQUARE} passes. The area of this case is smaller "
     "and passes all the same. " + RULE.format("0.015", "0.02"), "or more"),
    (with_t(0.05, -1), [-1, -1, -2.2, -3, -4],
     f"tried only 0.01 and 0.015 {SQUARE} pass. The area", "passes. The"),
    (with_t(0.025, -1), [-3, -1, -2.2],
     f"tried only 0.015 {SQUARE} passes. " + RULE.format("0.015", "0.025"),
     "all the same"),
    (with_t(0.025, -2.1), [-3, -1, -2.2],
     "The area of this case is no smaller and fails all the same.",
     "passes all"),
    (with_t(0.02, 1), [1, 1, 1],
     f"The test names no least area. From 0.01 {SQUARE} on every one that "
     f"was tried passes. The test names no upper end: 0.02 {SQUARE} is only",
     "all the same"),
    (with_t(0.005, 1), [1, 1, 1],
     "tried passes. The area of this case is smaller and passes all the "
     "same. The test names", "The papers"),
    (with_t(0.005, 3), [1, 1, 1],       # nothing is said of so small ones
     "tried passes. The test names no upper end", "all the same"),
    (with_t(0.03, 3), [1, 1, 1, 3, 1, 1, 1],
     f"every one that was tried passes but 0.03 {SQUARE}. The area of this "
     "case is no smaller and fails all the same.", "This report suggests")])
def test_which_area_it_suggests(camp_branch, own, ts, said, not_said):
    text, _ = read(other(camp_branch, own, ts))
    assert said in text and not_said not in text


@pytest.mark.parametrize("area, streams, t, last", [
    (60000, (18, 5), "1.88", "0.06"), (70000, (15, 3), None, "0.05")])
def test_an_area_beyond_the_last_one_that_is_tried(tmp_path, area, streams,
                                                   t, last):
    """0.07 km2 leaves too few streams on Camp Branch, and what lies between
    it and 0.05 need not."""
    found = seen(tmp_path, channel_area_m2=area)
    assert found.drops.own.streams == streams
    assert found.drops.others[-1].area == 50000
    text, tables = read(found)
    assert (f"|t| is {t}, and below 2" in text) == bool(t)
    assert (f"The test names no upper end: {last} {SQUARE} is only the "
            "largest area of the table that leaves 5 streams of each "
            "group.") in text
    assert tables["drops"][-1][0] == f"{area / 1e6:g} (this case)"
    assert f"above 0.05 {SQUARE}" not in text


@pytest.mark.parametrize("area", [
    3000, 5000, 6000, 8000, 12000, 20000, 40000, 50000, 60000, 66000, 70000])
def test_the_words_hold_for_the_table(tmp_path, area):
    """What the sentences claim is counted in the rows below which they
    stand, for areas of the case below, among and beyond the others."""
    text, tables = read(seen(tmp_path, channel_area_m2=area))
    rows = [(float(row[0].removesuffix(" (this case)")), "case" in row[0],
             min(int(row[1]), int(row[2])), row[6])
            for row in tables["drops"][1:]]
    number = r"([\d.]+)"
    least, but, below = re.search(
        f"This report suggests {number} {SQUARE} or more. From there on "
        f"every area that was tried passes(?: but (.+?) {SQUARE})?, and "
        "below it (?:none does|only (.+?) do)", text).groups()

    def listed(words):
        return [float(word) for word in re.findall(number, words or "")]
    least = float(least)
    # of the other areas: the round ones, so without that of the case unless
    # it is one of them
    others = [row for row in rows if not row[1] or area in (
        5000, 20000, 50000)]
    assert [size for size, _, _, word in others
            if size >= least and word == "no"] == listed(but)
    assert [size for size, _, _, word in others
            if size < least and word == "yes"] == listed(below)
    assert float(re.search(f"smallest area that passes: here {number} ",
                           text)[1]) == min(
        size for size, _, _, word in rows if word == "yes")
    assert float(re.search(f"no upper end: {number} {SQUARE} is only the "
                           "largest area of the table that leaves 5", text)[
        1]) == max(size for size, _, streams, _ in rows if streams >= 5)
    (size, _, streams, word), = (row for row in rows if row[1])
    odd = streams >= 5 and (word == "yes") == (size < least)
    assert ("all the same" in text) == odd


def test_streams_of_order_1_that_drop_further(camp_branch):
    text, _ = read(other(camp_branch, with_t(0.05, 2.5), [1, 1]))
    assert "So this area does not pass. The streams of order 1 drop further " \
        "than the others." in text


def test_a_pass_that_is_not_called_little(camp_branch):
    text, _ = read(other(camp_branch, with_t(0.05, -1), [1, 1]))
    assert "nothing against this area." in text and "says little" not in text


def test_the_number_of_streams_is_not_the_reason(camp_branch):
    """Karst has hundreds of them, and some drop much further than others."""
    text, _ = read(other(camp_branch, with_t(0.05, -1, 2960, 410, 0.9), [1]))
    assert "That says little: a difference of more than half of what the " \
        "streams of order 1 drop would have passed as well." in text
    assert "are few" not in text


def test_too_few_streams_for_the_area_of_the_case(camp_branch):
    text, tables = read(other(camp_branch, with_t(0.05, 0, 12, 4), [-3, 1]))
    assert (
        f"The channels of this case begin at 0.05 {SQUARE} and make 12 "
        "streams of order 1 and 4 of higher orders, without the one that "
        "leaves the basin. This report goes by the test only with 5 of each, "
        "so it cannot say whether this area passes.") in text
    assert "The area of this case is not there" in text
    assert tables["drops"][-1] == [
        "0.05 (this case)", "12", "4", "100.0", "100.0",
        "\N{EN DASH}", "too few streams"]
    # and where there is no stream at all of the higher orders
    alone = DropTest(1e5, np.array([3.0]), np.array([]))
    text, tables = read(other(camp_branch, alone, [-3, 1]))
    assert "1 stream of order 1 and 0 of higher orders" in text
    assert tables["drops"][-1][3:] == ["3.0"] + ["\N{EN DASH}"] * 2 + [
        "too few streams"]


def test_a_basin_in_which_no_area_leaves_enough_streams(camp_branch):
    text, tables = read(other(camp_branch, with_t(0.05, 0, 2, 1), []))
    assert "none leaves 5 streams of each group. In this basin the test " \
        "says nothing." in text
    assert "suggests more" not in text and "or more" not in text
    assert "The papers" not in text and not tables


def test_channels_that_begin_by_another_count(camp_branch):
    """Those of GRASS: their own streams are tested, and nothing else."""
    found = SimpleNamespace(case=camp_branch.case, drops=Drops(
        with_t(0.4, 0.5), known=False))
    text, tables = read(found)
    assert "So the test has nothing against this area." in text
    assert "No other area was tried, and none is suggested. GRASS lets a " \
        "channel begin where its own count" in text
    assert not tables and "<svg" not in "".join(heads.part(found))


def with_all_streams(camp_branch):
    """Cases that pass and that do not, with and without other areas."""
    for t in (0.5, -3):
        yield other(camp_branch, with_t(0.05, t), [-3, 1])
        yield other(camp_branch, with_t(0.05, t), [])
        yield SimpleNamespace(case=camp_branch.case, drops=Drops(
            with_t(0.05, t), known=False))


def test_a_map_of_the_streams_is_the_better_judge(camp_branch):
    """What the test cannot say stands on every page, a pass has it too."""
    for found in with_all_streams(camp_branch):
        text, _ = read(found)
        assert (
            "The test knows the heights and nothing else, and a map of the "
            "streams is the better judge.") in text
        assert "lay the channels of this case, network.gpkg, over a map" \
            in text
        assert "Where the map has many streams that the case lacks, the " \
            "area is more likely too large than too small, whatever the " \
            "test says." in text
        assert "it leaves out many small streams" in text
        assert "So a pass in a small basin says less." in text
        assert '<a href="https://www.usgs.gov/national-hydrography/' \
            'national-hydrography-dataset">National Hydrography' in "".join(
                heads.part(found))


def test_how_often_it_asks_for_too_much_is_that_of_the_record(camp_branch):
    """The table of scripts/acceptance/t27_mapped_streams.py."""
    def km(row, of):                    # for each km2
        return float(row[f"{of}_km_km2"])

    rows = [row for row in recorded("mapped.csv") if row["land"]]
    sizes = [float(row["basin_km2"]) for row in rows]
    assert 25 <= min(sizes) and max(sizes) <= 60
    fewer = [row for row in rows if km(row, "least") < km(row, "mapped")]
    # and with the area that the papers take
    theirs = [row for row in rows if row["smallest_km2"]
              and km(row, "smallest") < km(row, "mapped")]
    assert all(row in fewer for row in theirs)
    bare = {row["case"]: km(row, "least") for row in rows
            if km(row, "mapped") < 0.5 and row["more"] == "False"}
    assert {"karst", "sandhills"} <= {name.split("_")[0] for name in bare}
    assert min(bare.values()) > 1.4
    text, _ = read(camp_branch)
    assert (
        f"The test was tried in {len(rows)} basins of 25 to 60 {SQUARE} in "
        f"the United States. In {len(fewer)} of them the area that this "
        "report suggests gives fewer kilometres of channel than the USGS has "
        f"mapped as streams, and in {len(theirs)} of these the smallest area "
        "that passes does so too. And the test has nothing against channels "
        "in dunes and on karst, where hardly any streams are mapped.") in text


def test_the_suggestion_for_a_small_basin_is_that_of_the_record(camp_branch):
    """The table of scripts/acceptance/t27_constant_drop.py."""
    whole = {row["case"]: row["least_km2"] for row in recorded("basins.csv")
             if row["engine"] == "pyflwdir"}
    shares = [float(row["least_km2"]) / float(whole[row["inside"]])
              for row in recorded("small_basins.csv")
              if row["size"] == "2 to 4" and row["least_km2"]
              and whole[row["inside"]]]
    assert len(shares) > 200 and np.median(shares) == pytest.approx(0.1)
    text, _ = read(camp_branch)
    assert (
        "So a pass in a small basin says less. The area that is suggested "
        f"there is smaller too: for basins of 2 to 4 {SQUARE} it was a tenth "
        "of that for the larger ones around them, in the median.") in text


@both_engines
def test_the_surface_is_named(engine, tmp_path):
    """GRASS does not route on a filled map, and the case has none."""
    text, _ = read(seen(tmp_path, engine=engine))
    assert ("with its pits filled" in text) == (engine == "pyflwdir")


def test_the_channels_are_those_of_the_build(tmp_path):
    """Whoever writes another area into the configuration and does not build
    again has the old channels, and the report tells their area."""
    out, path = build(tmp_path)
    data = yaml.safe_load(path.read_text())
    data["routing"]["channel_area_m2"] = 7000
    path.write_text(yaml.safe_dump(data))
    found = look(path)
    assert found.changed == ["routing.channel_area_m2"]
    text = Page('<h2 id="it"></h2>' + "".join(land.network(found))).text("it")
    assert f"A channel begins where 0.0475715 {SQUARE} drain" in text
    assert f"The channels of this case begin at 0.0475715 {SQUARE}" in text
    assert "0.007 (this case)" not in text
    assert "|t| 1.40 at 0.0475715" in _heads(found).found


# ------------------------------- the chart -----------------------------
def test_the_marks_are_the_rows_of_the_table(camp_branch):
    svg = figures.drops(camp_branch.drops)
    _, tables = read(camp_branch)
    found = drawn(svg)
    said = {}
    for item in found["circle"] + found["path"]:
        if len(item):
            title, = item
            area, t, ones, others = re.fullmatch(
                rf"(\S+) {SQUARE}: t (\S+), (\S+) and (\S+) streams",
                title.text).groups()
            said[area] = t, ones, others, item.get("fill") != "#ffffff"
    assert said == {row[0].removesuffix(" (this case)"): (
        row[5], row[1], row[2], row[6] == "yes")
        for row in tables["drops"][1:]}
    # that of the case is another shape in another color
    own, = (item for item in found["path"] if len(item))
    assert own[0].text.startswith("0.0475715") and own.get("fill") == \
        figures.INK
    texts = [item.text for item in found["text"]]
    assert {"passed", "not passed", "this case", "t = 2", "t = -2",
            f"suggested: 0.01 {SQUARE} or more"} <= set(texts)


@pytest.mark.parametrize("t, full", [(-1.9, True), (-2.1, False)])
def test_the_key_of_the_chart(camp_branch, t, full):
    """A mark and its words, from left to right."""
    found = drawn(figures.drops(other(
        camp_branch, with_t(0.05, t), [-3, -1]).drops))
    marks = sorted([(float(item.get("cx")), item.get("fill"))
                    for item in found["circle"] if not len(item)])
    assert [color for _, color in marks] == [figures.WATER, "#ffffff"]
    own = [item for item in found["path"]
           if not len(item) and item.get("stroke") == figures.INK]
    assert [item.get("fill") for item in own] == [
        figures.INK if full else "#ffffff"]
    marks.append((float(re.match(r"M(\S+)", own[0].get("d"))[1]), ""))
    words = [(float(item.get("x")), item.text) for item in found["text"]
             if item.text in ("passed", "not passed", "this case")]
    assert [text for _, text in words] == ["passed", "not passed",
                                           "this case"]
    for (mark, _), (begins, _) in zip(marks, words):
        assert 5 < begins - mark < 15


def places(svg):
    """{area: (x, y)} of the round marks."""
    return {float(item[0].text.split()[0]): (float(item.get("cx")),
                                             float(item.get("cy")))
            for item in drawn(svg)["circle"] if len(item)}


def test_the_axes(camp_branch):
    """The same step for the same factor of the area, and t upwards."""
    found = other(camp_branch, with_t(1, 0), [-8, -2, 2, 4], begins=0.01)
    svg = figures.drops(found.drops)
    where = places(svg)
    x, y = zip(*(where[area] for area in (0.01, 0.015, 0.02, 0.03)))
    each = (x[3] - x[0]) / math.log(3)
    assert (x[1] - x[0], x[2] - x[0]) == pytest.approx(
        (each * math.log(1.5), each * math.log(2)), abs=0.2)
    assert (y[0] - y[1]) / 6 == pytest.approx((y[1] - y[2]) / 4, abs=0.1)
    # the two on the limit lie on the edges of the grey band
    band, = drawn(svg)["rect"]
    assert (y[2], y[1]) == pytest.approx((
        float(band.get("y")), float(band.get("y"))
        + float(band.get("height"))), abs=0.2)
    # the names of the areas stand below their marks
    named = {item.text: (float(item.get("x")), float(item.get("y")))
             for item in drawn(svg)["text"]
             if re.fullmatch(r"[\d.]+", item.text)
             and float(item.get("y")) > max(b for _, b in where.values())}
    assert list(named) == ["0.01", "0.02", "0.05", "0.1", "0.2", "0.5", "1"]
    assert (named["0.01"][0], named["0.02"][0]) == pytest.approx(
        (x[0], x[2]), abs=0.1)
    assert named["1"][0] - named["0.01"][0] == pytest.approx(
        each * math.log(100), abs=0.5)
    # nothing is outside of the picture
    wide, high = map(float, ElementTree.fromstring(svg).get(
        "viewBox").split()[2:])
    assert all(0 < a < wide and 0 < b < high for a, b in where.values())


@pytest.mark.parametrize("ts, begins, area", [
    ([-3, -4, 1, 1, 1], 0.01, 0.02), ([-3, -1, -4, -5, 1], 0.01, 0.05),
    ([-3, *[1] * 9], 0.01, 0.015), ([-3, 1, 1, 1, 1], 0.2, 0.3)])
def test_the_line_of_what_is_suggested(camp_branch, ts, begins, area):
    """It stands at that area, not at that of the case, with its words
    beside it."""
    found = other(camp_branch, with_t(0.1, 1), ts, begins)
    assert found.drops.least == pytest.approx(area * 1e6)
    svg = figures.drops(found.drops)
    line, = (item for item in drawn(svg)["path"]
             if re.fullmatch(r"M\S+ \S+V\S+", item.get("d"))
             and item.get("stroke-dasharray"))
    x, top, foot = map(float, re.fullmatch(
        r"M(\S+) (\S+)V(\S+)", line.get("d")).groups())
    where = places(svg)
    assert x == pytest.approx(where[area][0], abs=0.1)
    assert abs(x - where.get(0.1, (0,))[0]) > 5
    # from the top of the picture to its foot, past every mark
    assert top < min(y for _, y in where.values())
    assert foot >= max(y for _, y in where.values())
    words, = (item for item in drawn(svg)["text"]
              if item.text == f"suggested: {area:g} {SQUARE} or more")
    side = -1 if words.get("text-anchor") == "end" else 1
    assert float(words.get("x")) - x == pytest.approx(5 * side, abs=0.1)
    # on the side where the picture has room for them
    wide = float(ElementTree.fromstring(svg).get("viewBox").split()[2])
    assert 0 < x + side * 7 * len(words.text) < wide


def test_a_chart_without_the_case_and_without_a_least_area(camp_branch):
    found = other(camp_branch, with_t(0.05, 0, 12, 4), [-3, -4])
    svg = figures.drops(found.drops)
    texts = [item.text for item in drawn(svg)["text"]]
    assert "this case" not in texts and len(places(svg)) == 2
    assert not any("suggested" in text for text in texts)


def test_a_t_without_an_end_is_not_drawn(camp_branch):
    """Where all streams of a group drop alike."""
    alike = DropTest(2e4, np.full(6, 1.0), np.full(5, 2.0))
    for others in ((with_t(0.01, -3), alike), (alike,)):
        found = SimpleNamespace(case=camp_branch.case, drops=Drops(
            alike, others, len(others)))
        assert len(places(figures.drops(found.drops))) == len(others) - 1
        _, tables = read(found)
        assert tables["drops"][-1][-2:] == ["-inf", "no"]
