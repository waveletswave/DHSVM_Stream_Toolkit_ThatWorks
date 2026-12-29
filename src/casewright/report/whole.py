"""The report as one file: its first page, and the parts in their order."""

from datetime import timezone

import numpy as np
from rasterio.crs import CRS
from rasterio.warp import transform

from casewright import __version__
from casewright.forcing import clock_name
from casewright.report import land, origin, outcome
from casewright.report.checks import FAILED, NONE, OPEN, PASSED, checks
from casewright.report.look import MEASURED, MODELS, look
from casewright.report.page import (SQUARE, count, number, page, para, table,
                                    tag)
from casewright.standard_case import SAID, new_file

REPORT = "report.html"
PARTS = (                       # (id, title, what makes it)
    ("short", "In short", None),
    ("basin", "The basin and its outlet", land.basin),
    ("network", "The channels", land.network),
    ("ground", "Soil, vegetation and weather", land.ground),
    ("wader", "What wader found", outcome.wader),
    ("runs", "The runs", outcome.runs),
    ("flow", "The flow", outcome.flow),
    ("sources", "Where the data come from", origin.sources),
    ("parameters", "The parameters", origin.parameters),
    ("again", "How to make it again", origin.again),
    ("limits", "What this does not show", origin.limits))
NUMBER = {name: i for i, (name, *_) in enumerate(PARTS, start=1)}
OF_THE_BUILD = "basin", "network", "ground", "parameters"  # they show its case
# How the words of a check look, in the order in which they come.
LOOK = {FAILED: "bad", OPEN: "open", PASSED: "good", NONE: "none"}
WORDS = (                       # that a reader may not know
    ("casewright", "The program that made this case from maps, weather data "
     "and a file of settings. It wrote this report too."),
    ("DHSVM", "The Distributed Hydrology Soil Vegetation Model. It follows "
     "snow, evapotranspiration and the water in the soil in every cell of "
     "the grid and leads the water through the channels."),
    ("EF5", "The Ensemble Framework For Flash Flood Forecasting. Its model "
     "CREST keeps the water of every cell, and a kinematic wave leads it to "
     "the outlet."),
    ("wader", "A program of its own that looks for mistakes in the finished "
     "input of DHSVM."),
    ("Reach", "A stretch of channel from one confluence to the next."))


def write_report(path):
    """Write the report beside the case of the configuration ``path``;
    return what to tell the user."""
    found = look(path)
    made = checks(found)
    target = found.folder / REPORT
    text = page(f"Check report: {found.case.name}", body(found, made))
    with new_file(target, replace=True) as fresh:
        fresh.write_text(text, encoding="utf-8")
    return [*(f"{check.word}: {check.what}: {found.clean(check.found)}"
              for check in made if check.word in (FAILED, OPEN)),
            verdict(made), f"wrote {target}",
            "It shows the places of the weather, the precipitation and the "
            "flow. Before you pass it on, see whether the terms of the data "
            f"allow that: part {NUMBER['sources']} has them"]


def body(found, made):
    """The parts, one after the other."""
    yield tag("h1", f"Check report: {found.case.name}")
    yield para(f"Written by casewright {__version__} from the files of the "
               "case, which was built on "
               f"{found.manifest['created'][:10]}.", class_="under")
    for name, title, make in PARTS:
        yield tag("h2", f"{NUMBER[name]}. {title}", id=name)
        if name in OF_THE_BUILD and found.altered:
            yield para(
                tag("strong", f"The input of {_all(found.altered)} was "
                    "changed after the build. "), "This part shows what the "
                "build made, and not all of it is what the model read. Part "
                f"{NUMBER['runs']} names the files.")
        yield from make(found) if make else short(found, made)


# ---------------------------- the first page ---------------------------
def short(found, made):
    """What the case is, and what of it is in order."""
    yield para(_what(found))
    yield para(_result(found))
    yield para(tag("strong", verdict(made)), " ", *_warned(found))
    if found.altered:
        parts = [NUMBER[name] for name in OF_THE_BUILD]
        yield para(tag(
            "strong", f"The input of {_all(found.altered)} is not the one "
            "that the build wrote."), " The numbers of the parts "
            f"{_all(parts)} are those of the build, and the model had others. "
            f"Part {NUMBER['runs']} names the files.")
    compared = [item.kind for item in found.flows if item.places]
    if compared and MEASURED not in compared:
        yield para(tag("strong", "No flow in this report was measured."),
                   " Where the flow is compared, it is with the result of a "
                   "model.")
    order = list(LOOK)
    yield table(
        "checks", ["Looked at", "Limit", "Found", "", "Part"],
        [[check.what, check.limit, found.clean(check.found),
          tag("span", check.word, class_=f"word {LOOK[check.word]}"),
          tag("a", NUMBER[check.part], href=f"#{check.part}")]
         for check in sorted(made, key=lambda c: order.index(c.word))],
        "What was looked at. \"Not done\" means that nobody knows: a file "
        "is missing, a model has not run, or somebody has to say whether "
        "what was found is a mistake.")
    there = {name for key, name in MODELS.items() if key in found.runs}
    yield table(
        "words", ["Word", "What it means here"],
        [row for row in WORDS if row[0] not in set(MODELS.values()) - there])
    yield para(
        f"All times are on a clock of {clock_name(found.clock)}, that of "
        f"{'DHSVM' if 'dhsvm' in found.runs else 'the weather'} here, and a "
        "step has the time at which it begins.")
    yield tag("nav", tag("ol", *(tag("li", tag("a", title, href=f"#{name}"))
                                 for name, title, _ in PARTS)))


def _warned(found):
    """How many things the build warned of."""
    if found.said is None:
        return [f"What the build warned of was not kept, {SAID} is missing."]
    notes = origin.warnings(found)
    if not notes:
        return ["The build warned of nothing."]
    return [f"The build warned of {count(len(notes), 'thing')}: ",
            tag("a", f"part {NUMBER['limits']}", href="#limits"), "."]


def _what(found):
    """What the case is, in two sentences."""
    case, grid, period = found.case, found.case.grid, found.config.period
    models = [name for key, name in MODELS.items() if key in found.runs]
    of = f"the input of {' and '.join(models)}" if models \
        else "a data set for hydrological models"
    first, last = (outcome.time(
        moment.astimezone(timezone.utc).replace(tzinfo=None) + found.clock)
        for moment in (period.start, period.end))
    return (
        f"The case {case.name} is {of}, for a basin of "
        f"{number(case.network.outlets.drainage_area.max() / 1e6, 2)} "
        f"{SQUARE} at {_where(case)}, on a grid of {grid.rows} rows and "
        f"{grid.cols} columns with cells of {number(grid.dx, 1)} m. It "
        f"covers the time from {first} to {last} in steps of "
        f"{outcome.step(period.timestep)}.")


def _where(case):
    """The middle of the basin in degrees."""
    x, y = case.grid.centres(*np.nonzero(
        case.fields["basin_mask"].values == 1))
    (lon,), (lat,) = transform(case.grid.crs, CRS.from_epsg(4326),
                               [float(x.mean())], [float(y.mean())])
    return (f"{abs(lat):.3f}\N{DEGREE SIGN} {'N' if lat >= 0 else 'S'}, "
            f"{abs(lon):.3f}\N{DEGREE SIGN} {'E' if lon >= 0 else 'W'}")


def _all(names):
    """``a``, ``a and b`` or ``a, b and c``."""
    *others, last = map(str, names)
    return f"{', '.join(others)} and {last}" if others else last


def _result(found):
    """How much fell on the basin, and how much runs out of it."""
    said = []
    if found.case.forcing:
        rain = land.by_month(found.case, found.clock).precipitation.sum()
        said.append(f"In this time {number(rain)} mm of rain and snow fall "
                    "on the basin in the weather of the case.")
    flows = []
    for key, run in found.runs.items():
        volume = outcome.at_the_outlet(found, key)
        if volume is not None and run.finished:
            area = float(found.case.network.outlets.drainage_area.max())
            flows.append(f"{number(1000 * float(volume.sum()) / area)} mm "
                         f"with {MODELS[key]}")
    if flows:
        said.append(f"The flow at the outlet is {' and '.join(flows)}.")
    return " ".join(said)


def verdict(made):
    """What the checks come to, those that apply to the case."""
    made = [check for check in made if check.word != NONE]
    failed, undone = (sum(check.word == word for check in made)
                      for word in (FAILED, OPEN))
    text = (f"{failed} of {count(len(made), 'check')} "
            f"{'is' if failed == 1 else 'are'} not passed."
            if failed else "Nothing that was looked at is out of order: "
            f"{count(len(made) - undone, 'check')} passed.")
    return text + (f" {count(undone, 'check')} "
                   f"{'was' if undone == 1 else 'were'} not done."
                   if undone else "")
