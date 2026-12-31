"""Whether the area at which channels begin passes the constant drop test, and
which one the report suggests.

It is told and nothing else: the area is the user's, and no channel of the
case is another one for it. The test itself is in constant_drop.py. It knows
the heights alone and can be wrong either way, so an area that does not pass is
no mistake until somebody has looked at a map of the streams.
"""

from casewright.constant_drop import CELLS, LEAST, LIMIT
from casewright.report import figures
from casewright.report.page import (SQUARE, count, number, para, plain, table,
                                    tag)

KM2 = 1e6
# basins in which the test was tried, and in how many fewer km of channel than
# the USGS has mapped as streams come from the area that the report suggests,
# and from the smallest one that passes:
# docs/audit/constant_drop_2026_12_31/mapped.csv
BASINS, TOO_FEW, SMALLEST_TOO_FEW = 62, 14, 6
WHAT = "The area at which channels begin, by the constant drop test"
WANTED = f"|t| below {LIMIT:g}: streams of order 1 drop about as far as others"
PAPERS = ("Tarboton and others, 1991", "10.1002/hyp.3360050107"), \
    ("Tarboton and Ames, 2001", "10.1061/40569(2001)166")
STREAMS = "https://www.usgs.gov/national-hydrography/" \
    "national-hydrography-dataset"


def verdict(drops):
    """Whether the area of the case passes; and in words, with what is
    suggested."""
    own = drops.own
    if not own.enough:
        return False, (f"{_groups(own)} at {km2(own.area)}, and this report "
                       f"asks for {LEAST} of each. {_short(drops)}")
    ones, others = own.streams
    text = (f"|t| {said(abs(own.t))} at {km2(own.area)}, from {ones:,} and "
            f"{others:,} streams")
    if own.passes:
        little = ", which says little" if own.vague else ""
        return True, f"{text}{little}. {_short(drops)}"
    return False, (
        f"{text}, so this area does not pass. {_short(drops)}. Somebody has "
        "to say whether a map of the streams agrees")


def _short(drops):
    """What is suggested, in a few words."""
    if not drops.known:
        return "No other area can be tried, part 3 says why"
    if not drops.others:
        return f"No area leaves {LEAST} of each"
    # where the area of the case does not go with it, the words show that this
    # is no slip
    passes_too = drops.at_odds and drops.own.passes
    another = drops.at_odds and not drops.own.passes
    if drops.begins:
        area = ("another one, " if another else "") + (
            f"not less than {km2(drops.least)}" if drops.least
            else f"more than {km2(drops.others[-1].area)}")
    else:
        area = ("any other" if another else "any") + \
            f" from {km2(drops.others[0].area)} on"
    return f"Suggested: {area}" + (
        ", though this area passes too" if passes_too else "")


# ------------------------------- the part ------------------------------
def part(found):
    """The same at length, with the numbers of every area that was tried."""
    drops = found.drops
    first, second = (tag("a", name, href=f"https://doi.org/{doi}")
                     for name, doi in PAPERS)
    yield tag("h3", "The area at which channels begin")
    yield para(
        "This report has no survey of the places where channels begin. The "
        "constant drop test (", first, "; ", second, ") looks in the "
        "elevation map for a sign that those of this case begin too high on "
        "the slopes. A stream has order 1 from where it begins, and one more "
        "below the place where two of the same order meet. It is the whole "
        "way of one order, through one reach or several, and its drop is how "
        "much lower the place is where it runs into another stream" + (
            ", on the elevation map with its pits filled"
            if "elevation_routing" in found.case.fields else "") + ". The "
        "streams of a river network tend to drop about as far in the mean, "
        "whatever their order. Where channels are drawn up the slopes, those "
        "of order 1 are many and short, and they drop less.")
    yield para(_here(drops.own))
    if not drops.known:
        yield para(
            "No other area was tried, and none is suggested. GRASS lets a "
            "channel begin where its own count of the land above reaches the "
            "area. It spreads what a cell drains over several lower ones, "
            "and the case does not keep that count. So the case does not "
            "tell where the channels would begin with another area.")
    elif drops.others:
        yield para(
            f"The same for other areas, from {CELLS} cells on, as long as "
            f"each of the two groups has {LEAST} streams:")
        yield figures.figure(
            figures.drops(drops),
            "t at each area, below 0 where the streams of order 1 drop less "
            "than the others. In the grey band the test is passed."
            + ("" if drops.own.enough else " The area of this case is not "
               "there, for it leaves too few streams."))
        yield table(
            "drops", [f"Channels begin at, {SQUARE}", "Streams of order 1",
                      "Streams of higher orders", "Mean drop of order 1, m",
                      "Mean drop of the others, m", "t", "Passed"],
            _rows(drops), "The constant drop test. The stream that leaves "
            "the basin is cut there and does not count.", range(6),
            wide=True)
        yield para(*_suggested(drops))
    else:
        yield para(
            f"Other areas were tried from {CELLS} cells on, and none leaves "
            f"{LEAST} streams of each group. In this basin the test says "
            "nothing.")
    yield para(
        "The test knows the heights and nothing else, and ",
        tag("strong", "a map of the streams is the better judge."),
        f" The test was tried in {BASINS} basins of 25 to 60 {SQUARE} in the "
        f"United States. In {TOO_FEW} of them the area that this report "
        "suggests gives fewer kilometres of channel than the USGS has mapped "
        f"as streams, and in {SMALLEST_TOO_FEW} of these the smallest area "
        "that passes does so too. And the test has nothing against channels "
        "in dunes and on karst, where hardly any streams are mapped. So "
        "before you take another area, lay the channels of this case, "
        "network.gpkg, over a map of the streams, such as the ",
        tag("a", "National Hydrography Dataset", href=STREAMS),
        " of the USGS, which has not been updated since October 2023. Where "
        "the map has many streams that the case lacks, the area is more "
        "likely too large than too small, whatever the test says. The other "
        "way round the map says less: it leaves out many small streams, so a "
        "channel can be there without being on it.")
    yield para(
        "A larger basin has more streams, and there the test refuses areas "
        "that it lets pass in a small one of the same land. So a pass in a "
        "small basin says less. The area that is suggested there is smaller "
        f"too: for basins of 2 to 4 {SQUARE} it was a tenth of that for the "
        "larger ones around them, in the median. This report changes "
        "nothing. With another area (routing.channel_area_m2) the case has "
        "other channels and another flow, and it has to be built again.")


def _here(own):
    """The test for the channels of the case."""
    if not own.enough:
        return (f"The channels of this case begin at {km2(own.area)} and "
                f"make {_groups(own)}, without the one that leaves the "
                f"basin. This report goes by the test only with {LEAST} of "
                "each, so it cannot say whether this area passes.")
    ones, others = own.streams
    first, higher = own.means
    text = (
        f"The channels of this case begin at {km2(own.area)} and make "
        f"{ones:,} streams of order 1, which drop {number(first, 1)} m in "
        f"the mean, and {others:,} of higher orders, which drop "
        f"{number(higher, 1)} m, without the one that leaves the basin. The "
        f"two means are {number(abs(first - higher), 1)} m apart, and "
        "chance alone explains a difference of up to "
        f"{number(own.chance, 1)} m here: |t| is {said(abs(own.t))}, and "
        f"below {LIMIT:g} the test is passed. ")
    if not own.passes:
        return text + ("So this area does not pass. The streams of order 1 "
                       + ("drop less than the others, which can mean that "
                          "channels begin too high on the slopes."
                          if first < higher
                          else "drop further than the others."))
    return text + "So the test has nothing against this area." + (
        " That says little: a difference of more than half of what the "
        "streams of order 1 drop would have passed as well."
        if own.vague else "")


def _rows(drops):
    """The table, with the area of the case in its place."""
    for test in drops.every:
        here = " (this case)" if test is drops.own else ""
        yield [plain(test.area / KM2) + here,
               *(f"{streams:,}" for streams in test.streams),
               *(number(mean, 1) for mean in test.means),
               *([said(test.t), "yes" if test.passes else "no"]
                 if test.enough else [number(None), "too few streams"])]


def _suggested(drops):
    """Which area the report suggests, by which rule, and how clear that
    is."""
    areas, own = drops.others, drops.own
    below, above = (_list(tests) for tests in drops.odd)
    one = len(drops.odd[0]) == 1
    beside = f" but {above}" if above else ""
    if drops.least:
        yield tag("strong",
                  f"This report suggests {km2(drops.least)} or more.")
        yield (f" From there on every area that was tried passes{beside}, "
               "and below it " + (f"only {below} {'does' if one else 'do'}."
                                  if below else "none does."))
    elif drops.begins:
        yield tag("strong",
                  f"This report suggests more than {km2(areas[-1].area)}.")
        yield (" Of the areas that were tried "
               + (f"only {below} {'passes' if one else 'pass'}."
                  if below else "none passes."))
    else:
        yield tag("strong", "The test names no least area.")
        yield (f" From {km2(areas[0].area)} on every one that was tried "
               f"passes{beside}.")
    if drops.at_odds:
        yield " The area of this case is " + (
            "smaller and passes" if own.passes
            else "no smaller and fails") + " all the same."
    if drops.begins and drops.smallest:
        yield (" The suggestion follows a rule of this report: it parts best "
               "the areas that fail from those that pass. The papers, and "
               "TauDEM, the program of their first author, take the smallest "
               f"area that passes: here {km2(drops.smallest)}.")
    yield (f" The test names no upper end: {km2(drops.largest)} is only the "
           f"largest area of the table that leaves {LEAST} streams of each "
           "group.")


# -------------------------------- pieces -------------------------------
def km2(area):
    return f"{plain(area / KM2)} {SQUARE}"


def said(t):
    """t in two decimals, or in as many as show its side of the limit."""
    for digits in range(2, 9):
        text = number(t, digits)
        if (abs(float(text.replace(",", ""))) < LIMIT) == (abs(t) < LIMIT):
            break
    return text


def _groups(test):
    ones, others = test.streams
    return (f"{count(ones, 'stream')} of order 1 and {others:,} of higher "
            "orders")


def _list(tests):
    """``0.02 km2`` or ``0.02 and 0.05 km2``; nothing for none."""
    if not tests:
        return ""
    *some, last = [plain(test.area / KM2) for test in tests]
    return (f"{', '.join(some)} and {last}" if some else last) + f" {SQUARE}"
