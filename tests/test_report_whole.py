"""The report as a whole (casewright/report/whole.py and its parts) and the
command that writes it."""

import json
import os
import re
import shutil
from dataclasses import replace
from datetime import timedelta
from html.parser import HTMLParser
from pathlib import Path

import geopandas as gpd
import numpy as np
import pytest
import yaml
from rasterio.crs import CRS
from rasterio.warp import transform
from report_case import (HOUR, START, WAVE, build, run_dhsvm, run_ef5,
                         set_report, streamflow)
from shapely import contains_xy
from test_dhsvm_input import DHSVM, camp_branch
from test_ef5 import GOOD_LOG
from test_report_checks import ask, flow, path_of, report
from test_report_wader import FLATS, THREE, says
from test_routing import configuration

from casewright import ADDRESS, __version__
from casewright.cli import main
from casewright.dhsvm.input_set import at_the_example
from casewright.dhsvm.settings import CONSTANTS
from casewright.report import land, origin, outcome, whole
from casewright.report.checks import FAILED, NONE, OPEN, PASSED
from casewright.report.look import look, without_report
from casewright.report.page import Paths
from casewright.report.wader import RULES
from casewright.report.whole import NUMBER, PARTS, WORDS
from casewright.standard_case import (OVERSTORY_VALUES, SOIL_VALUES,
                                      VEGETATION_VALUES, checksum, read_case)


class Page(HTMLParser):
    """A report as a reader sees it: the text of each part, its tables by
    their ids as lists of rows, and every address in it."""

    def __init__(self, text):
        super().__init__()
        self.tags, self.parts, self.tables, self.ids = [], {}, {}, []
        self.links, self.loaded, self.part, self.rows = [], [], None, None
        self.cell, self.quiet, self.over = False, False, None
        self.feed(text)
        self.close()

    def handle_starttag(self, tag, attrs):
        said = dict(attrs)
        self.tags.append(tag)
        self.ids += [said["id"]] if "id" in said else []
        self.links += [said["href"]] if tag == "a" else []
        self.loaded += [value for key, value in attrs
                        if key in ("src", "href", "xlink:href", "data")
                        and tag != "a"]
        self.quiet |= tag in ("style", "svg")
        if tag == "h2":
            self.part = self.parts.setdefault(said["id"], [])
        elif tag == "table":
            self.rows = self.tables.setdefault(said["id"], [])
        elif tag == "tr":
            self.rows.append([])
        elif tag in ("td", "th"):
            self.rows[-1].append("")
            self.cell = True
            if "rowspan" in said:
                self.over = [len(self.rows[-1]) - 1, int(said["rowspan"])]

    def handle_endtag(self, tag):
        if tag in ("style", "svg"):
            self.quiet = False
        elif tag in ("td", "th"):
            self.cell = False
        elif tag == "tr" and self.over:     # a cell of a row above
            place, left = self.over
            if len(self.rows[-1]) == place:
                self.rows[-1].append(self.rows[-2][place])
            self.over = [place, left - 1] if left > 1 else None
        elif self.part is not None and tag in ("p", "h2", "h3", "li", "pre",
                                               "caption", "figcaption"):
            self.part.append("\n")

    def handle_data(self, data):
        if self.quiet:
            return
        if self.cell:
            self.rows[-1][-1] += data
        elif self.part is not None:
            self.part.append(data)

    def text(self, part):
        return " ".join("".join(self.parts[part]).split())


@pytest.fixture(scope="module")
def made(tmp_path_factory):
    """A case that both models have run, in a folder whose name has a space
    and the name of somebody."""
    folder = tmp_path_factory.mktemp("work") / "Anna Maria"
    folder.mkdir()
    out, _ = build(folder)
    run_dhsvm(out / "dhsvm")
    run_ef5(out / "ef5", {"outlet": 1.1 * WAVE})
    streamflow(folder / "before.txt", {"outlet_1": 0.98 * WAVE})
    ask(folder, DHSVM_NET_014=(0, 2))
    report(folder, flow(source="the case of <Smith & Sons>", version="v2",
                        licence="public domain"),
           expected_findings=[{"rule": FLATS, "warnings": 2,
                               "says": says(FLATS),
                               "reason": "flats of the DEM"}])
    return folder


@pytest.fixture(scope="module")
def page(made):
    return Page(written(made))


def written(folder):
    """The report of the case in ``folder``."""
    assert main(["report", str(path_of(folder))]) == 0
    return (folder / "out" / "report.html").read_text(encoding="utf-8")


@pytest.fixture
def case(made, tmp_path):
    """A copy that a test may change, without a report."""
    folder = shutil.copytree(made, tmp_path / "case",
                             ignore=shutil.ignore_patterns("report.html"))
    ask(folder, DHSVM_NET_014=(0, 2))
    return folder


# ------------------------------- the file ------------------------------
def test_the_command(case, capsys):
    path = path_of(case)
    end = (f"wrote {case / 'out' / 'report.html'}\n"
           "It shows the places of the weather, the precipitation and the "
           "flow. Before you pass it on, see whether the terms of the data "
           "allow that: part 8 has them\n")
    assert main(["report", str(path)]) == 0
    assert capsys.readouterr().out == (
        "Nothing that was looked at is out of order: 29 checks passed.\n"
        + end)
    # what is not in order is told on the screen too
    (case / "wader.json").unlink()
    run_dhsvm(case / "out" / "dhsvm", error=1.5)
    assert main(["report", str(path)]) == 0
    assert capsys.readouterr().out == (
        "not done: Errors in the input of DHSVM that nobody expected: there "
        "is no file wader.json\n"
        "not passed: The mass error of DHSVM, without the rounding of its "
        "sums: 33.3333%, 1.500 mm of 4.50 mm; with the rounding 1.500 mm\n"
        "1 of 27 checks is not passed. 1 check was not done.\n" + end)


def test_a_model_that_the_case_is_not_for(tmp_path, capsys):
    """It has a row that says so, and no part in the count."""
    out, path = build(tmp_path, {"wader": None}, models={"dhsvm": DHSVM})
    run_dhsvm(out / "dhsvm")
    capsys.readouterr()
    page = Page(written(tmp_path))
    assert "EF5" not in capsys.readouterr().out
    row, = [row for row in page.tables["checks"] if "EF5" in row[0]]
    assert row[:4] == ["EF5 came to its end", "\N{EN DASH}",
                       "the case is not for EF5", NONE]
    assert page.tables["checks"][-1] == row


def test_a_report_while_the_models_run(case):
    """They write in blocks, so that their files are there and still empty."""
    for name, last in (("dhsvm/output/Streamflow.Only", "Mass.Final.Balance"),
                       ("ef5/output/discharge.csv", "results.json")):
        path = case / "out" / name
        path.write_text("")
        (path.parent / last).unlink()
    checks = {row[0]: row[2:4] for row in Page(written(case)).tables["checks"]}
    for model in ("DHSVM", "EF5"):
        assert checks[f"{model} came to its end"] == ["0 of 24 steps", FAILED]


def test_the_same_files_make_the_same_report(case):
    first = written(case)
    assert written(case) == first
    # an older one gives way, and nothing else is left
    path = case / "out" / "report.html"
    path.write_text("an old one")
    assert written(case) == first
    assert sorted(p.name for p in path.parent.iterdir()) == [
        "build.sha256", "build.txt", "build.yaml", "dhsvm", "ef5",
        "report.html", "standard_case"]


def test_the_report_is_the_same_from_every_folder(case, monkeypatch):
    path, source = path_of(case), "models/first, runs/of/Smith"
    report(case, flow(source=source, version="v2", licence="CC0"))
    first = written(case)
    assert source in first
    for folder in (case, case / "out" / "ef5", case.parent):
        monkeypatch.chdir(folder)
        assert main(["report", os.path.relpath(path)]) == 0
        assert (case / "out" / "report.html").read_text(
            encoding="utf-8") == first


def test_the_report_stands_alone(made, page):
    path = made / "out" / "report.html"
    text = path.read_text(encoding="utf-8")
    assert path.stat().st_size < 2e6
    assert "script" not in page.tags and "link" not in page.tags
    assert not re.search(r"\son\w+=|@import|url\(", text)
    assert all(address.startswith("data:image/png;base64,")
               for address in page.loaded)
    # what is no part of the page itself is an address to follow
    assert {link for link in page.links if link[0] == "#"} == {
        f"#{name}" for name in NUMBER}
    assert len(page.ids) == len(set(page.ids))
    assert text.count("<h1>") == 1


def test_no_absolute_path_and_no_folder_of_somebody(made, page):
    text = (made / "out" / "report.html").read_text(encoding="utf-8")
    assert "Anna" not in text and str(made.parent) not in text
    assert str(Path.home()) not in text and "/tmp/" not in text
    inner = re.sub(r"<style>.*?</style>|<svg.*?</svg>|</?\w[^>]*>", " ", text,
                   flags=re.S)
    assert not re.search(r"(?<![\w./~:\N{HORIZONTAL ELLIPSIS}-])/\w+/", inner)


def test_nothing_that_was_not_meant_for_others(case):
    """What the review found in a report: the comments of the configuration,
    and paths and addresses as they stood there."""
    said = ("# li@univ.edu; do not share\n# from janedoe@hydro01:/data/x\n"
            "# file:///home/janedoe/secret/x.tif\n")
    for path in path_of(case), case / "out" / "build.yaml":
        path.write_text(said + path.read_text())
    report(case, flow(
        name="the run of /home/janedoe/secret/before",
        source="file:///home/janedoe/secret/x.tif and /Users/Jane Doe/My "
        "Lab/y.tif, by janedoe@hydro01:/data/z.nc",
        version="https://user:pw@example.org/v2.tif?token=SECRET123",
        licence="public domain"))
    text = written(case)
    for word in ("univ.edu", "do not share", "janedoe", "Jane Doe", "My Lab",
                 "hydro01", "secret", "SECRET123", "user:pw", "file:"):
        assert word not in text, word
    for name in ("x.tif", "y.tif", "z.nc", "example.org/v2.tif",
                 "the run of \N{HORIZONTAL ELLIPSIS}/before"):
        assert name in text, name


def test_every_part_is_there_and_says_something(page):
    assert list(page.parts) == [name for name, *_ in PARTS]
    assert len(PARTS) == 11
    for name, title, _ in PARTS:
        text = page.text(name)
        assert text.startswith(f"{NUMBER[name]}. {title}")
        assert len(text) > 150, name


# ------------------------------ the numbers ----------------------------
def test_what_the_first_page_says(made, page):
    text = page.text("short")
    case = read_case(made / "out" / "standard_case")
    assert "The case camp_branch is the input of DHSVM and EF5, for a " \
        "basin of 3.39 km\N{SUPERSCRIPT TWO} at 35.175\N{DEGREE SIGN} N, " \
        "83.549\N{DEGREE SIGN} W" in text
    assert "from 2016-05-31 19:00 to 2016-06-01 19:00 in steps of 1 h" in text
    rain = case.forcing.values["precipitation"].sum()   # one station
    assert f"In this time {rain:.0f} mm of rain and snow fall on the basin " \
        "in the weather of the case." in text
    volume = WAVE[1:].sum() / 3390.29
    assert f"at the outlet is {volume:.0f} mm with DHSVM and " \
        f"{1.1 * WAVE.sum() / 3390.29:.0f} mm with EF5" in text
    assert "on a clock of UTC-5, that of DHSVM here" in text
    rows = page.tables["checks"]
    assert rows[0] == ["Looked at", "Limit", "Found", "", "Part"]
    assert {row[3] for row in rows[1:]} == {PASSED}
    assert {row[4] for row in rows[1:]} <= {str(n) for n in NUMBER.values()}
    assert [row[0] for row in page.tables["words"][1:]] == [
        word for word, _ in WORDS]
    notes = [line for line in (made / "out" / "build.txt").read_text(
        ).splitlines() if line.startswith("note: ")]
    assert f"The build warned of {len(notes)} things: part 11." in text
    assert "is not the one that the build wrote" not in text
    # the flow is compared with that of a model alone
    assert "No flow in this report was measured. The other flows are " \
        "results of models too. Where a difference is small, two runs " \
        "agree, and neither of them is shown to be right." in text
    # all of the rows for these findings are passed
    assert "wader finds 2 warnings that the configuration knows, with a " \
        "reason for each rule: part 5." in text
    assert "DHSVM begins with a cold start: no snow, and the soil at its " \
        "field capacity. EF5 begins with a cold start: no snow and empty " \
        "channels." in text


def test_the_first_page_tells_with_what_the_flow_is_compared(made, page):
    """And how large the differences are where no check has a limit (the
    reader's test: the largest one stood in part 7 alone)."""
    assert page.tables["beside"] == [
        ["The flow of", "Beside", "Was that measured?",
         "Largest difference of a volume, %",
         "Largest difference of a month, %", "Limit, %"],
        ["DHSVM", "the run before: the case of <Smith & Sons>",
         "no, the result of a model", "+2.04 (the outlet, all)",
         "+2.04 (the outlet, 2016-05)", "5"],
        ["EF5", "DHSVM, the other model of this case",
         "no, the result of a model", "+10.00 (the outlet, all)",
         "+10.00 (the outlet, 2016-05)", "none"]]
    assert list(page.tables).index("beside") < list(page.tables).index(
        "checks")


def test_the_largest_differences_of_several_places(made):
    found = look(path_of(made))
    item = found.flows[0]
    place, = item.places

    def at(name, limit, volume, months):
        return replace(place, name=name, limit=limit, measures={
            **place.measures, "volume": volume, "winter": None}, years={},
            months=months)
    places = (at("the outlet", 5.0, 1.0, {"2016-05": None, "2016-06": -3.0}),
              at("reach 7", 10.0, -4.0, {"2016-05": 37.36}))
    for more, limit in ((), "5 to 10"), (
            (at("reach 9", None, None, {}),), "5 to 10, not at each place"):
        found.flows = [replace(item, places=(*places, *more)),
                       replace(item, problem="it is not there", places=()),
                       replace(item, kind="gauge", described=("", "", ""),
                               places=more or places[1:])]
        rows = Page('<h2 id="it"></h2>' + whole._others(found)
                    ).tables["beside"][1:]
        assert rows[0][3:] == ["-4.00 (reach 7, all)",
                               "+37.36 (reach 7, 2016-05)", limit]
        assert rows[1][:3] == ["DHSVM", "the run before", "yes, at a gauge"]
        assert rows[1][3:] == (["\N{EN DASH}", "\N{EN DASH}", "none"] if more
                               else ["-4.00 (reach 7, all)",
                                     "+37.36 (reach 7, 2016-05)", "10"])
        assert len(rows) == 2


def test_a_flow_with_the_name_of_a_model(case, capsys):
    """The report would have two of that name."""
    report(case, flow(name="ef5"))
    assert main(["report", str(path_of(case))]) == 1
    assert "report.flows.1.name: ef5 stands for the model of the case in " \
        "the report" in capsys.readouterr().err


def test_the_input_of_a_model_was_changed_after_the_build(case):
    """The parts that show the case of the build say so, and the first page
    before all else (the first and the second mistake of the review)."""
    page = Page(written(case))
    said = "The input of DHSVM was changed after the build."
    assert not [name for name in page.parts if said in page.text(name)]
    by_hand("dhsvm/INPUT", "Lateral Conductivity 1", "1.0")(case)
    run_dhsvm(case / "out" / "dhsvm")
    ask(case, DHSVM_NET_014=(0, 2))
    page = Page(written(case))
    assert [name for name in page.parts if said in page.text(name)] == [
        "basin", "network", "ground", "parameters"]
    assert "This part shows what the build made, and not all of it is what " \
        "the model read. Part 6 names the files." in page.text("parameters")
    assert "The input of DHSVM is not the one that the build wrote. The " \
        "numbers of the parts 2, 3, 4 and 9 are those of the build, and the " \
        "model had others. Part 6 names the files." in page.text("short")
    assert page.tables["checks"][1][:4] == [
        "The input of DHSVM is the one that the build wrote",
        "every file has the checksum of the build",
        "1 of its 14 files is changed: INPUT", FAILED]
    rows = {row[0]: row[1:] for row in page.tables["steps"]}
    assert rows["Input beside what the build wrote"] == [
        "1 of its 14 files is changed: INPUT",
        f"none of its {len(built(case, 'ef5'))} files is changed"]


def built(case, model):
    """The lines of build.sha256 on the input of a model."""
    lines = (case / "out" / "build.sha256").read_text().splitlines()
    return [line for line in lines if f"  {model}/" in line]


def test_what_is_not_in_order_comes_first(case):
    (case / "wader.json").unlink()
    run_dhsvm(case / "out" / "dhsvm", error=1.5)
    rows = Page(written(case)).tables["checks"][1:]
    assert [row[3] for row in rows[:3]] == [FAILED, OPEN, PASSED]
    assert {row[3] for row in rows[2:]} == {PASSED}


def test_the_basin(made, page):
    case = read_case(made / "out" / "standard_case")
    outlet, = case.network.outlets.itertuples()
    x, y = case.grid.centres(outlet.row, outlet.col)
    assert page.tables["outlets"][1:] == [[
        str(outlet.reach_id), str(outlet.row), str(outlet.col),
        f"{x:,.1f}", f"{y:,.1f}", f"{outlet.elevation:.2f}", "3.390"]]
    text = page.text("basin")
    assert "The basin has 4,276 cells of 28.2 m, 3.390 km" in text
    assert "The elevation comes from 3DEP." in text
    assert "The polygon that the user gave has 3.436 km\N{SUPERSCRIPT TWO} " \
        "in cells of the grid: a cell counts if its middle lies in the " \
        "polygon." in text
    assert "There is no other place where water leaves the basin." in text
    assert "lower than the outlet" not in text
    assert "DHSVM does not read the flow directions by which the basin was " \
        "found." in text
    assert "From every cell of this basin that way leads to a channel" in text


def test_the_area_of_the_polygon_is_that_of_its_cells(tmp_path):
    """One whose border cuts through cells has another area of its own."""
    path = configuration(tmp_path)
    data = yaml.safe_load(path.read_text())
    data["grid"]["resolution"] = 30
    path.write_text(yaml.safe_dump(data))
    assert main(["build", str(path)]) == 0
    polygon, = gpd.read_file(data["basin"]["polygon"]).geometry
    # the grid of the case, 6 km to every side of its corner
    x, y = read_case(tmp_path / "out" / "standard_case").grid.centres(0, 0)
    steps = 30 * np.arange(-200, 201)
    cells = contains_xy(polygon, *np.meshgrid(x + steps, y + steps)).sum()
    own, counted = polygon.area / 1e6, cells * 900 / 1e6
    assert f"{own:.3f}" != f"{counted:.3f}"
    assert f"The polygon that the user gave has {counted:.3f} km" in Page(
        written(tmp_path)).text("basin")


def test_the_channels(made, page):
    network = read_case(made / "out" / "standard_case").network
    rows = page.tables["reaches"][1:]
    assert [row[0] for row in rows] == ["0.01 to 0.1", "0.1 to 1", "1 to 10"]
    assert sum(int(row[1]) for row in rows) == len(network.reaches)
    assert sum(float(row[2]) for row in rows) == pytest.approx(
        network.reaches.length.sum() / 1000, abs=0.15)
    small = network.reaches[network.reaches.drainage_area < 1e5]
    assert rows[0][3] == " / ".join(f"{v:.4f}" for v in (
        small.slope.min(), small.slope.median(), small.slope.max()))
    cuts = network.channel_cells
    cuts = cuts[cuts.reach_id.isin(small.reach_id)].cut_depth
    assert rows[0][6] == " / ".join(f"{v:.2f}" for v in (
        cuts.min(), cuts.median(), cuts.max()))
    assert "0.95 of the depth of the soil in the cell" in page.text("network")


def test_the_ground(made, page):
    assert page.tables["soil_classes"][1:] == [
        ["sandy_loam", "4,276", "100.0",
         "defaults of casewright, not calibrated"]]
    (name, cells, part, has, _), = page.tables["vegetation_classes"][1:]
    assert (name, cells, part, has) == ("forest", "4,276", "100.0",
                                        "overstory of 20 m over 95% of a "
                                        "cell, understory of 1.5 m")
    text = page.text("ground")
    assert "Its times were read as the end of an interval on a clock of " \
        "UTC-5." in text
    assert "The sunlight fits the sun: none of its records is more than" \
        in text
    assert "No record was missing, and none was filled in." in text


def test_the_months_of_the_weather(made, page):
    """Their sums, on the clock of the report: two months in a run of a
    day."""
    case = read_case(made / "out" / "standard_case")
    forcing = case.forcing.values
    rain = forcing["precipitation"].sum(axis=1)
    evaporation = forcing["reference_evapotranspiration"]
    evaporation = evaporation.reshape(len(rain), -1).mean(axis=1)
    heat = forcing["air_temperature"].mean(axis=1, dtype="float64")
    rows = page.tables["months"][1:]
    assert [row[0] for row in rows] == ["2016-05", "2016-06", "All"]
    for row, part in zip(rows, (slice(0, 5), slice(5, None), slice(None))):
        assert row[1:] == [f"{rain[part].sum():.1f}",
                           f"{heat[part].mean():.1f}",
                           f"{evaporation[part].sum():.1f}"]


def test_what_wader_found(case, page):
    text = page.text("wader")
    assert "wader 0.1.0 looked at 40 rules" in text
    assert "The answer lacks" not in text
    assert "Findings that nobody expected None." in text
    assert "unexpected" not in page.tables and "lost" not in page.tables
    (rule, _, said, why), = page.tables["expected"][1:]
    assert (rule, said, why) == (
        FLATS, f"2 warnings: what {FLATS} says", "flats of the DEM")
    assert [row[2] for row in page.tables["rules"][1:]] == [
        "2 warnings" if name == FLATS else "in order" for name in RULES]
    ask(case, DHSVM_NET_014=(7, 1), rules=THREE, outcomes={
        "DHSVM-MAP-001": "skip", "DHSVM-CFG-001": "error"})
    page = Page(written(case))
    assert "The answer lacks 37 of the 40 rules that this report knows: " \
        "DHSVM-CFG-002, " in page.text("wader")
    tables = page.tables
    (rule, _, more, said), = tables["unexpected"][1:]
    assert (rule, more) == (FLATS, "7 errors")
    assert said == says(FLATS) + "".join(
        f"error {n} of {FLATS}" for n in range(1, 6)) + "and 3 more"
    assert tables["lost"][1:] == [[
        FLATS, f"2 warnings: {says(FLATS)}",
        f"7 errors and 1 warning: {says(FLATS)}", "flats of the DEM"]]
    assert [row[2] for row in tables["rules"][1:]] == [
        "not evaluated", "7 errors and 1 warning", "does not apply"]
    # where it finds nothing, the first page speaks of nothing that is known
    ask(case)
    assert "wader finds" not in Page(written(case)).text("short")


def test_wader_was_not_asked(case):
    (case / "wader.json").unlink()
    text = Page(written(case)).text("wader")
    assert "wader was not asked, or its answer is not here: there is no " \
        "file wader.json" in text
    assert "wader check dhsvm INPUT --json > ../wader.json" in text


def test_the_runs(page):
    rows = {row[0]: row[1:] for row in page.tables["steps"][1:]}
    assert page.tables["steps"][0] == ["", "DHSVM", "EF5"]
    assert rows["The first step begins"] == ["2016-05-31 19:00"] * 2
    assert rows["The last step ends"] == ["2016-06-01 19:00"] * 2
    assert rows["Steps of the output"] == ["24", "24"]
    assert rows["Came to its end"] == ["yes", "yes"]
    assert rows["Begins with"][0].startswith("a cold start")
    assert "it is not the real state of this time" not in page.text("runs")
    balance = {row[0]: row[2:] for row in page.tables["balance"][1:]}
    assert len(balance) == 16
    assert balance["Precip/Inflow"] == ["4.500", "100.00"]
    assert balance["Final Soil Moisture"] == ["524.631", "11,658.47"]
    assert balance["Mass Error (mm)"] == ["0.001", "0.02"]
    # each line has its meaning
    assert all(row[1] for row in page.tables["balance"])


def test_the_flow(page):
    head, (place, here, there, limit, *more) = page.tables["flow_1"]
    # one year is the whole time and has no column of its own
    assert head[3:] == ["Limit, %", "All, %", "Nov to Mar, %", "Low flow, %",
                        "High flow, %", "Daily NSE"]
    assert (place, here, limit) == ("the outlet", "3.390", "5")
    assert there == "\N{EN DASH}"       # nobody said what drains there
    assert more[0] == "+2.04"           # 1 / 0.98
    assert page.tables["flow_1_months"][1:] == [["2016-05", "+2.04"],
                                                ["2016-06", "+2.04"]]
    (place, here, there, *more), = page.tables["flow_2"][1:]
    assert (place, here, there, more[0]) == ("the outlet", "3.390", "3.390",
                                             "+10.00")
    assert page.tables["flow_2_months"][1:] == [["2016-05", "+10.00"],
                                                ["2016-06", "+10.00"]]
    text = page.text("flow")
    assert "No flow in this report was measured." in text
    assert "It comes from the case of <Smith & Sons> (v2); its terms: " \
        "public domain." in text
    # behind the measures that need an example
    high = [np.quantile(values, 0.99) / 3600 for values in (
        WAVE[1:], 0.98 * WAVE[1:])]
    assert "In the first comparison these are the steps from " \
        f"{high[0]:.3f} m\N{SUPERSCRIPT THREE}/s on, and from " \
        f"{high[1]:.3f} m\N{SUPERSCRIPT THREE}/s on in the other flow." \
        in text
    assert "that day has" not in text       # no day is there as a whole
    assert "Both are results of models of this case." in text
    assert "The same by month, on a clock of UTC-5." in text.split(
        "EF5 beside DHSVM")[-1]


def test_a_flow_of_several_years_has_a_column_for_each(case):
    """The names of the years are those of the run, and none is lost."""
    found = look(path_of(case))
    place, = found.flows[0].places
    place.years.update({"2017": 1.234, "2018": None})
    head, row = list(outcome._beside(found, found.flows[0], 1))[2].split(
        "<tbody>")
    assert re.findall(r">([^<>]*20\d\d[^<>]*), %<", head) == [
        *place.years]
    assert "+1.23" in row and "\N{EN DASH}" in row


# ------------------------------- the origin ----------------------------
def test_the_sources(made, page):
    manifest = json.loads((made / "out" / "standard_case" / "manifest.json"
                           ).read_text())
    rows = {row[0]: row[1:] for row in page.tables["data"][1:]}
    assert rows.keys() == manifest["sources"].keys()
    dem = manifest["sources"]["dem"]
    assert rows["dem"][1:] == ["2022-07-25", "public domain"]
    assert "3DEP" in rows["dem"][0] and dem["sha256"] in rows["dem"][0]
    assert "Terms that nobody stated:" in page.text("sources")
    # and those of the flows beside that of the case, which are in no build
    total = checksum(made / "before.txt")
    assert page.tables["flows"][1:] == [[
        "the run before", f"the case of <Smith & Sons>{total}", "v2",
        "public domain"]]


def test_the_source_of_a_flow_that_nobody_describes(case):
    report(case, flow(name="a run in /home/li/x", path="gone.txt"))
    page = Page(written(case))
    assert page.tables["flows"][1:] == [[
        "a run in \N{HORIZONTAL ELLIPSIS}/x", "not statedthe file is not "
        "there", "\N{EN DASH}", "not stated"]]
    # what holds for two of them stands there once: the version, the terms
    report(case, flow(name="one"), flow(name="another"))
    there = written(case).split('id="flows"')[1].split("</table>")[0]
    assert there.count('rowspan="2"') == 2
    report(case, flows=[])
    assert "flows" not in Page(written(case)).tables


def test_the_curves_of_the_channels_are_formulas(page):
    """A reader took `depth 0.23 0.294` for the depth of the cut."""
    rows = {row[0]: row[1:] for row in page.tables["settings"][1:]}
    assert re.fullmatch(
        r"\w+: width = [\d.]+ A\^[\d.]+; bank height = [\d.]+ A\^[\d.]+",
        rows["channels.hydraulic_geometry"][0])
    assert origin._curves({"region": None, "width": [2, 0.5],
                           "depth": [0.25, 0.3]}) == \
        "width = 2 A^0.5; bank height = 0.25 A^0.3"


def test_every_parameter_of_dhsvm(made, page):
    case = read_case(made / "out" / "standard_case")
    rows = {row[0]: row[1:] for row in page.tables["soil_1"][1:]}
    item, = case.soil.classes
    assert len(rows) == len(SOIL_VALUES)
    for name, value in item.values.items():
        got, unit, source = rows[name.replace("_", " ")]
        first = value[0] if isinstance(value, (list, tuple)) else value
        assert float(got.split()[0]) == pytest.approx(first, rel=1e-6)
        assert source == item.sources[name]
        assert unit == ("" if SOIL_VALUES[name][0] == "1"
                        else SOIL_VALUES[name][0])
    plants = page.tables["vegetation_1"][1:]
    assert plants[0] == ["Overstory"]
    under = plants.index(["Understory"])
    assert under - 1 == len(VEGETATION_VALUES) + len(OVERSTORY_VALUES)
    assert len(plants) - under - 1 == len(VEGETATION_VALUES)
    assert all(len(row) == 1 or row[1] and row[3] for row in plants)


def test_the_constants_and_the_options(page):
    rows = page.tables["constants"][1:]
    assert [row[0] for row in rows] == [item.key for item
                                        in CONSTANTS.values()]
    assert [row[3] for row in rows].count("the same") == 13
    assert rows[0] == ["Reference Height", "36",
                       "m, height of the wind of the forcing", "75"]
    text = page.text("parameters")
    assert "13 of them are the same as in PNNL's example of the Chiwawa, a " \
        "river in the Cascades of Washington. This basin lies elsewhere, so " \
        "they come from another basin, and somebody has to choose them for " \
        "this one. 2 are not in that example, and have the values that " \
        "DHSVM takes by itself there. 1 has another value than there." in text
    # the two that the example does not have
    assert [row[3] for row in rows if "none" in row[3]] == [
        "none; there DHSVM takes 0.125 by itself",
        "none; there DHSVM takes 0.85 by itself"]
    # and three that nobody asked for (N5 of the second review)
    assert page.tables["fixed"][1:] == [
        ["Impervious Fraction", "0", "the part of a cell that is sealed, for "
         "each vegetation class", "the same"],
        ["Snow LAI Multiplier", "0.0005", "DHSVM asks for it and does not "
         "use it", "the same"],
        ["Outside Basin Value", "0", "in the mask", "the same"]]
    assert "Whether one of the user's was calibrated, and for which basin, " \
        "only the user knows." in text
    options = {row[0]: row[1:] for row in page.tables["options"][1:]}
    assert options["Shading"] == [
        "FALSE", "every cell gets the sunlight of flat ground",
        "set by casewright"]
    assert options["Gradient"][2] == "the user, models.dhsvm.gradient"
    assert options["Interpolation"][2] == \
        "a default of casewright, forcing.interpolation"


def test_the_constants_of_the_basin_that_pnnls_example_has(made):
    """There they are no numbers from elsewhere, and the page does not call
    them so."""
    found = look(path_of(made))
    grid = found.case.grid
    # as it is, on the middle of PNNL's map, and 60 km beside that
    for place, there in ((None, False), ((664868.6, 5319497.1), True), (
            (604868.6, 5319497.1), False), ((724868.6, 5319497.1), False), (
            (664868.6, 5259497.1), False), ((664868.6, 5379497.1), False)):
        if place:
            found.case.grid = replace(grid, crs=CRS.from_epsg(32610),
                                      west=place[0], north=place[1])
        text = Page('<h2 id="it"></h2>' + "".join(origin._constants(found))
                    ).text("it")
        assert ("This basin lies on the map of that example, so they do not "
                "come from another basin." in text) == there, place
        assert ("This basin lies elsewhere" in text) != there, place
    # the numbers of a place hold in one zone of UTM alone
    beside = CRS.from_epsg(32611)
    (x,), (y,) = transform(CRS.from_epsg(32610), beside, [664868.6],
                           [5319497.1])
    for west, north, there in ((x, y, True), (664868.6, 5319497.1, False)):
        found.case.grid = replace(grid, crs=beside, west=west, north=north)
        assert at_the_example(found.case) == there


def test_a_sealed_part_that_somebody_wrote(case):
    by_hand("dhsvm/INPUT", "Impervious Fraction 1", "0.25")(case)
    rows = {row[0]: row[1:] for row in Page(written(case)).tables["fixed"]}
    assert rows["Impervious Fraction"][0::2] == ["0.25", "0"]


def test_the_sealed_part_of_several_classes(made):
    """Each number of it stands there once, and a line that somebody took
    out of the file is not there."""
    found = look(path_of(made))
    sealed, = [item for item in found.entries
               if item.key == "Impervious Fraction 1"]
    found.entries = [
        *(item for item in found.entries if item.key != "Snow LAI Multiplier"),
        replace(sealed, key="Impervious Fraction 2"),
        replace(sealed, key="Impervious Fraction 13", value="0.5")]
    rows = Page('<h2 id="it"></h2>' + "".join(origin._constants(found))
                ).tables["fixed"][1:]
    assert [(row[0], row[1], row[3]) for row in rows] == [
        ("Impervious Fraction", "0 0.5", "the same 0"),
        ("Outside Basin Value", "0", "the same")]


def test_the_parameters_of_ef5(made, page):
    """Every one of the control file, and the numbers of the grids."""
    rows = {row[0]: row[1:] for row in page.tables["ef5"][1:]}
    text = (made / "out" / "ef5" / "control.txt").read_text()
    named = set(re.findall(r"(?m)^([A-Z]\w*?)(?:_GRID)?=", text.split(
        "[CrestParamSet")[1].split("[Task")[0]))
    assert rows.keys() == named - {"GAUGE"}
    assert rows["IM"][0] == "0" and rows["IM"][2] == "the user"
    assert rows["TH"][0] == "0.5 in 284 cells, 1e+09 in 3,992 cells"
    assert re.fullmatch(r"[\d.]+ / [\d.]+ / [\d.]+", rows["LEAKI"][0])
    # ALPHA of the cells without a channel is no number of a river
    assert " / 1 " not in rows["ALPHA"][0] + " "
    assert rows["WM"][2].startswith("derived: ")
    assert all(row[1] and row[2] for row in rows.values())


def test_how_to_make_it_again(made, page):
    text = "".join(page.parts["again"])
    steps = ["casewright build case.yaml", "cd out/dhsvm",
             "wader check dhsvm INPUT --json > ../../wader.json",
             "DHSVM INPUT", "cd out/ef5", "ef5 control.txt > ef5.log",
             "casewright report case.yaml"]
    places = [text.index(step) for step in steps]
    assert places == sorted(places)
    assert f"casewright build {path_of(made).name}" in text
    # the configuration is there as a whole, but for its folders
    shown = yaml.safe_load(text.split("no build reads it.")[1])
    read = yaml.safe_load((made / "out" / "build.yaml").read_text())
    assert shown.keys() == read.keys() | {"report"}
    assert shown["models"] == read["models"]
    assert shown["case"] == read["case"]
    assert shown["dem"]["path"] == "\N{HORIZONTAL ELLIPSIS}/dem.tif"
    assert shown["report"]["flows"][0]["name"] == "the run before"
    programs = dict(page.tables["software"][1:])
    # the code of this test can be in a clone, and its commit in none but it
    code = "[0-9a-f]{7}( and changes that are in no commit)?"
    there, number = re.escape(ADDRESS), re.escape(__version__)
    assert re.fullmatch(
        f"{there} at {code}, {number}"
        fr"|{there}, {number}\. manifest.json does not name the commit"
        fr"|commit {code}, {number}\. It is not known to be in {there}: it "
        "can be one of a fork, or somebody's own", programs["casewright"])
    assert programs["DHSVM, the one that the input is written for"] == \
        "https://github.com/pnnl/DHSVM-PNNL at e6f333d"
    assert programs["EF5, the one that the input is written for"] == \
        "https://github.com/chrimerss/EF5 at ac5b513"
    assert programs["wader, whose answer is in part 5"] == \
        "https://github.com/waveletswave/wader, 0.1.0. The answer does " \
        "not name the commit; its rules have the numbers of the 40 at " \
        "commit ca3fdf2"
    # the log of this run does not begin with a version
    assert "EF5, the one that ran, by its log" not in programs
    assert "Each of these repositories says in its README how the program " \
        "is installed. The commands below call it by its name, so it has to " \
        "be on the PATH. DHSVM writes its version into none of its files, " \
        "so this report cannot say which one ran." in text


def test_the_ef5_that_ran(case):
    run_ef5(case / "out" / "ef5", log=(
        "****\n**           Version 1.3.3            **\n"
        "**   Last modified date: 2023-02-14   **\n****\n" + GOOD_LOG))
    assert ["EF5, the one that ran, by its log", "1.3.3 of 2023-02-14"] in \
        Page(written(case)).tables["software"]


def test_a_configuration_that_was_changed_since(case):
    path = path_of(case)
    data = yaml.safe_load(path.read_text())
    data["channels"] = {"manning_n": 0.05}
    path.write_text(yaml.safe_dump(data))
    text = Page(written(case)).text("again")
    assert "The configuration was changed since: channels.manning_n. The " \
        "case is that of the one below." in text
    assert "0.05" not in text


def test_what_the_report_does_not_show(made, page):
    text = page.text("limits")
    assert "Whether the flow is right. It was compared with no measured " \
        "flow." in text
    assert "The first months of DHSVM. It starts cold" in text
    assert "What snow does to the flow of EF5." in text
    # with maps that keep the light (the record of T23)
    assert "On the Chiwawa, a steep basin of 446 km2, to leave it out " \
        "changed the flow of a year by at most 1.4% with the default " \
        "values, in the mean of 6 or 22 years, and took 4 to 7% off the " \
        "flow of May." in text
    # what no file shows (N4)
    assert "A file that was another one while the model ran and was put " \
        "back later, with its own time, looks untouched here." in text
    for line in (made / "out" / "build.txt").read_text().splitlines():
        if line.startswith("note: "):
            assert " ".join(line[7:].split()) in text


def test_with_a_gauge_the_report_does_not_say_that_nothing_was_measured(
        case):
    lines = [f"{START + (n + 1) * HOUR:%Y-%m-%dT%H:%M},{value / 3600:.7f}"
             for n, value in enumerate(WAVE)]
    (case / "gauge.csv").write_text("\n".join(["time,flow", *lines]))
    report(case, flow(
        kind="gauge", name="USGS 1", form="table", path="gauge.csv",
        stamp="end", points=[{"reach": "outlet", "column": "flow"}]))
    page = Page(written(case))
    for part in "short", "flow":
        assert "No flow in this report was measured" not in page.text(part)
    assert "The other flow, USGS 1, is measured at a gauge." in \
        page.text("flow")
    assert [row[2] for row in page.tables["beside"][1:]] == [
        "yes, at a gauge", "yes, at a gauge", "no, the result of a model"]
    assert "compared with no measured flow" not in page.text("limits")
    assert {"flow_1", "flow_2", "flow_3"} <= page.tables.keys()


# ----------------------------- less of a case --------------------------
def test_models_that_have_not_run(case):
    for name in "dhsvm", "ef5":
        shutil.rmtree(case / "out" / name / "output")
        (case / "out" / name / "output").mkdir()
    page = Page(written(case))
    assert "No model has left a flow." in page.text("flow")
    rows = {row[0]: row[1:] for row in page.tables["steps"][1:]}
    assert rows["Steps of the output"] == ["it has not run"] * 2
    assert rows["Output written"] == ["\N{EN DASH}"] * 2
    assert "DHSVM wrote no Mass.Final.Balance." in page.text("runs")
    assert "The flow at the outlet" not in page.text("short")
    # and nothing is compared
    assert "No flow in this report was measured" not in page.text("short")
    assert "beside" not in page.tables
    assert "Whether a model read the files" not in page.text("limits")


def test_a_model_that_left_no_flow_at_the_outlet(case):
    """Somebody changed what DHSVM writes."""
    run_dhsvm(case / "out" / "dhsvm", {"reach_12": WAVE})
    page = Page(written(case))
    rows = {row[0]: row[2:4] for row in page.tables["checks"]}
    assert rows["The flow of DHSVM"] == ["it has left none at the outlet",
                                         OPEN]
    assert "at the outlet is " \
        f"{1.1 * WAVE.sum() / 3390.29:.0f} mm with EF5." in page.text("short")
    assert page.text("flow").count("Not compared: ") == 2
    assert "Not compared: one of the two has left no flow at the outlet" in \
        page.text("flow")


def test_a_case_of_the_terrain_alone(tmp_path):
    path = configuration(tmp_path)
    assert main(["build", str(path)]) == 0
    page = Page(written(tmp_path))
    assert list(page.parts) == [name for name, *_ in PARTS]
    assert "is a data set for hydrological models" in page.text("short")
    assert "on a clock of UTC, that of the weather here" in page.text("short")
    assert "The case has no input of DHSVM." in page.text("runs")
    assert "The case has no input of EF5." in page.text("runs")
    assert not page.tables.keys() & {"soil_1", "constants", "ef5", "weather"}
    assert page.text("ground").count("The case has none") == 3


def test_a_case_for_ef5_alone(tmp_path):
    from test_ef5_input import EF5, WEATHER
    path = camp_branch(tmp_path, models={"ef5": EF5}, forcing=WEATHER)
    assert main(["build", str(path)]) == 0
    run_ef5(tmp_path / "out" / "ef5")
    page = Page(written(tmp_path))
    assert "is the input of EF5, for" in page.text("short")
    assert "on a clock of UTC, that of the weather here" in page.text("short")
    # its words are explained all the same: the checks name both models
    assert [row[0] for row in page.tables["words"][1:]] == [
        word for word, _ in WORDS]
    assert "constants" not in page.tables and "ef5" in page.tables
    assert "DHSVM writes its version" not in page.text("again")
    assert not [row for row in page.tables["software"] if "DHSVM" in row[0]]


def by_hand(file, key, value):
    """Somebody changes a line of the input of a model."""
    def change(case):
        path = case / "out" / file
        lines = path.read_text().splitlines()
        at, = [i for i, line in enumerate(lines)
               if re.match(rf"{key}\s*=", line)]
        lines[at] = f"{key}={value}" if value else ""
        path.write_text("\n".join(lines) + "\n")
    return change


@pytest.mark.parametrize("break_it, said", [
    (lambda case: shutil.rmtree(case / "out"), "standard_case"),
    (lambda case: (case / "out" / "dhsvm" / "INPUT").write_text("[A]\nb\n"),
     "INPUT, line 2: not understood"),
    (lambda case: path_of(case).write_text("a: 1"), "schema_version"),
    (by_hand("dhsvm/INPUT", "Model Start", "soon"),
     "INPUT: Model Start is no time: soon"),
    (by_hand("dhsvm/INPUT", "Model End", "05/2016"),
     "INPUT: Model End is no time: 05/2016"),
    (by_hand("dhsvm/INPUT", "Model End", "6/1/2016-18:00:00.0"),
     "INPUT: Model End is no time: 6/1/2016-18:00:00.0"),
    (by_hand("dhsvm/INPUT", "Time Step", "an hour"),
     "INPUT: Time Step is no number: an hour"),
    (by_hand("dhsvm/INPUT", "Reference Height", "3o"),
     "INPUT: Reference Height is no number: 3o"),
    (by_hand("ef5/control.txt", "TIME_END", "soon"),
     "control.txt: soon is no time"),
    (by_hand("ef5/control.txt", "TIMESTEP", "1 hour"),
     "control.txt: 1 hour is no time step"),
    (by_hand("ef5/control.txt", "TIMESTEP", None),
     "control.txt: 'timestep' is missing"),
    (lambda case: (case / "out" / "ef5" / "control.txt").write_text(""),
     "control.txt: has 0 sections [task], not one"),
    (lambda case: (case / "out" / "ef5" / "control.txt").unlink(),
     "control.txt: cannot be read"),
    (lambda case: (case / "out" / "ef5" / "control.txt").write_text("[A]\nb"),
     "control.txt, line 2: not understood"),
    (by_hand("ef5/control.txt", "WM", "much"),
     "control.txt: WM is no number: much"),
    (lambda case: next((case / "out" / "ef5").rglob("wm*.tif")).unlink(),
     "wm")])
def test_a_case_that_cannot_be_read(case, capsys, break_it, said):
    break_it(case)
    capsys.readouterr()
    assert main(["report", str(path_of(case))]) == 1
    err = capsys.readouterr().err
    assert err.startswith("casewright: ") and said in err
    assert not (case / "out" / "report.html").exists()


# -------------------------------- pieces -------------------------------
@pytest.mark.parametrize("value, said", [
    ([0.434] * 3, "0.434 in each"), ([7.114, 6.923, 7.0], "7.114 6.923 7"),
    ([0.5], "0.5"), (0.00000523, "0.00000523"),
    ({"width": [3.12, 0.415], "region": "appalachian_highlands"},
     "width 3.12 0.415; region appalachian_highlands"), (True, "True")])
def test_a_value_in_words(value, said):
    assert origin.said(value) == said


def test_a_configuration_as_it_is_printed():
    """What it says and no more: no comment, no section `report`, and every
    text without its folders."""
    text = ("# li@univ.edu; do not share\ncase:\n  name: a  # of Jane\n"
            "report:\n  # what\n  flows:\n    - name: b\n\n# the grid\n"
            "grid:\n  resolution: 1\n  sizes: [1.0e-3, 2]\n"
            "  days: [{a: x, b: true}]\n  said: >-\n    a long\n    line\n"
            f"  more: {'word ' * 40}\n  /home/li/key: 1\n"
            "  time: 2016-06-01T00:00:00Z\n  path: '/home/li/My Lab/x: y'\n"
            "  none: null\n")
    clean = Paths.of(Path("/w/out"), Path("/w"))
    shown = origin.written(without_report(text), clean)
    assert shown.splitlines() == [
        "case:", "  name: a", "grid:", "  resolution: 1",
        "  sizes: [0.001, 2]", "  days:", "  - a: x", "    b: true",
        "  said: a long line", "  more:" + " word" * 40,
        "  \N{HORIZONTAL ELLIPSIS}/key: 1",
        "  time: 2016-06-01 00:00:00+00:00",
        "  path: '\N{HORIZONTAL ELLIPSIS}/x: y'", "  none: null"]
    said = yaml.safe_load(shown)
    data = yaml.safe_load(text)
    assert said["grid"].pop("path") == "\N{HORIZONTAL ELLIPSIS}/x: y"
    del data["report"], data["grid"]["path"], data["grid"]["/home/li/key"]
    assert said["grid"].pop("\N{HORIZONTAL ELLIPSIS}/key") == 1
    assert said == data


def test_months_belong_to_the_clock_of_the_report(made):
    case = read_case(made / "out" / "standard_case")
    utc, west = (land.by_month(case, timedelta(hours=hours))
                 for hours in (0, -5))
    assert list(utc.index) == ["2016-06-01"] and list(utc.steps) == [24]
    assert list(west.index) == ["2016-05-01", "2016-06-01"]
    assert list(west.steps) == [5, 19]
    assert west.precipitation.sum() == pytest.approx(
        utc.precipitation.sum())


def test_classes_of_the_drainage_area():
    area = np.array([0.0476, 0.3, 1.0, 3.39])
    import pandas as pd
    assert land._decades(pd.Series(area)) == [(0.01, 0.1), (0.1, 1.0),
                                              (1.0, 10.0)]
    # none of them is empty
    assert land._decades(pd.Series([0.05, 20.0])) == [(0.01, 0.1),
                                                      (10.0, 100.0)]


@pytest.mark.parametrize("state, begin, said", [
    ({"folder": "s", "stamp": "10.01.2017.00.00.00"}, None,
     "the state of 2017-10-01 00:00, the end of another run")])
def test_where_a_run_starts(made, state, begin, said):
    from casewright.config import GivenStates
    found = look(path_of(made))
    run = found.runs["dhsvm"]
    options = replace(found.config.dhsvm, start=GivenStates(
        Path(state["folder"]), state["stamp"]))
    found.config = replace(found.config, dhsvm=options)
    assert outcome.beginning(found, run).startswith(said)


def test_the_report_of_a_changed_section_is_new(case):
    before = written(case)
    set_report(path_of(case), {})
    after = written(case)
    assert before != after
    assert "report.wader names no file with its answer" in after
