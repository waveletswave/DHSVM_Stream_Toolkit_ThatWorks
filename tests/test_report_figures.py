"""The figures of a report (casewright/report/figures.py)."""

import re
import warnings
import xml.etree.ElementTree as ElementTree
from dataclasses import replace
from datetime import datetime, timedelta

import numpy as np
import pandas as pd
import pytest
import rasterio
from rasterio.errors import NotGeoreferencedWarning
from rasterio.io import MemoryFile
from test_dhsvm_input import camp_branch

from casewright.cli import main
from casewright.report import figures
from casewright.standard_case import read_case


@pytest.fixture(scope="module")
def case(tmp_path_factory):
    folder = tmp_path_factory.mktemp("camp_branch")
    assert main(["build", str(camp_branch(folder))]) == 0
    return read_case(folder / "out" / "standard_case")


def drawn(svg):
    """The elements of a figure, by name. It is XML that is well formed."""
    found = {}
    for item in ElementTree.fromstring(svg).iter():
        found.setdefault(item.tag, []).append(item)
    return found


def pictures(svg):
    """The colors of each picture in a figure, (4, rows, columns)."""
    import base64
    found = []
    for item in drawn(svg)["image"]:
        kind, data = item.get("href").split(",")
        assert kind == "data:image/png;base64"
        with warnings.catch_warnings(), MemoryFile(
                base64.b64decode(data)) as file:
            warnings.simplefilter("ignore", NotGeoreferencedWarning)
            with file.open() as src:
                table = src.colormap(1)
                index = src.read(1)
        found.append(np.array([table[i] for i in range(len(table))])[index])
    return found


def words(svg):
    return [item.text for item in drawn(svg)["text"]]


# ------------------------------- pictures ------------------------------
def test_a_picture_is_what_another_program_reads():
    index = np.arange(12).reshape(3, 4) % 3
    data = figures.png(index, ["#257de0", "#000102", None])
    with warnings.catch_warnings(), MemoryFile(data) as file:
        warnings.simplefilter("ignore", NotGeoreferencedWarning)
        with rasterio.open(file.name) as src:
            assert src.driver == "PNG" and src.shape == (3, 4)
            assert (src.read(1) == index).all()
            table = src.colormap(1)
    assert table[0] == (0x25, 0x7d, 0xe0, 255)
    assert table[1] == (0, 1, 2, 255)
    assert table[2][3] == 0             # clear


# --------------------------------- maps --------------------------------
def test_the_map_of_the_basin(case):
    grid = case.grid
    svg = figures.terrain_map(case, [
        ("inside & on it", grid.west + 40, grid.north - 40),
        ("far away", grid.west - 1, grid.north)])
    found = drawn(svg)
    titles = [item.text for item in found["title"]]
    outlet, = case.network.outlets.itertuples()
    assert titles == ["inside & on it",
                      f"the outlet, row {outlet.row}, column {outlet.col}"]
    # a line for each reach, those that carry more water wider
    group, = found["g"]
    widths = [float(line.get("stroke-width")) for line in group]
    area = case.network.reaches.drainage_area.to_numpy()
    assert len(widths) == len(area)
    assert np.argmax(widths) == np.argmax(area) and max(widths) == 3
    colors, = pictures(svg)
    inside = case.fields["basin_mask"].values == 1
    assert colors.shape[:2] == inside.shape
    # grey, and darker in the basin
    assert (colors[..., 0] == colors[..., 1]).all()
    assert colors[inside][:, 0].mean() < colors[~inside][:, 0].mean() - 30
    # the mark of the outlet lies on its cell
    mark, = (item for item in found["circle"] if len(item))
    picture, = found["image"]
    scale = float(picture.get("width")) / grid.cols
    assert float(picture.get("height")) / grid.rows == \
        pytest.approx(scale, rel=1e-3)
    assert float(mark.get("cx")) == pytest.approx(
        (outlet.col + 0.5) * scale, abs=0.06)
    assert float(mark.get("cy")) == pytest.approx(
        (outlet.row + 0.5) * scale, abs=0.06)
    assert {"outlet", "weather", "channels", "edge of the basin"} <= \
        set(words(svg))
    assert "other outlets" not in words(svg)


def test_the_largest_outlet_is_the_outlet(case):
    network = case.network
    more = [network.outlets.assign(reach_id=2, row=7, col=9,
                                   drainage_area=area) for area in (5e5, 1e5)]
    several = replace(case, network=replace(network, outlets=pd.concat(
        [*more, network.outlets], ignore_index=True)))
    svg = figures.terrain_map(several, [])
    outlet, = network.outlets.itertuples()
    assert [item.text for item in drawn(svg)["title"]] == [
        "another outlet, row 7, column 9"] * 2 + [
        f"the outlet, row {outlet.row}, column {outlet.col}"]
    assert "other outlets" in words(svg) and "weather" not in words(svg)


def test_a_channel_goes_on_in_the_next_reach(case):
    """The line of a reach ends in the first cell of the one below."""
    made = figures._Map(case.grid, case.grid.cols)        # a unit for a cell
    lines = [re.findall(r"([\d.]+) ([\d.]+)", part) for part in re.findall(
        r' d="M([^"]+)"', made.channels(case.network))]
    reaches = case.network.reaches
    first = {reach: line[0] for reach, line in zip(reaches.reach_id, lines)}
    below = [(line[-1], first[reach]) for reach, line in zip(
        reaches.downstream_id, lines) if reach in first]
    assert len(lines) == len(reaches) and len(below) == len(reaches) - 1
    assert all(end == begin for end, begin in below)


def test_a_place_on_the_map(case):
    grid = case.grid
    made = figures._Map(grid, 300, left=10, top=20)
    assert made.of(grid.west, grid.north) == made.at(0, 0) == (10, 20)
    assert made.of(grid.west + 3 * grid.dx, grid.north - 2 * grid.dy) == \
        pytest.approx(made.at(2, 3))
    assert made.at(grid.rows, grid.cols) == pytest.approx(
        (10 + made.width, 20 + made.height))


def test_a_map_is_no_larger_than_its_place(case):
    """Neither a long basin nor one of many cells."""
    long = figures._Map(replace(case.grid, rows=4000, cols=500), 780)
    assert long.height == pytest.approx(560) and long.width < 780
    wide = figures._Map(replace(case.grid, rows=500, cols=4000), 780)
    assert wide.width == pytest.approx(780) and wide.height < 560
    cells = np.arange(1000 * 1700).reshape(1000, 1700)
    thin = figures._thin(cells)
    assert thin.shape == (500, 850) and thin[1, 1] == cells[2, 2]
    assert figures._thin(cells[:900, :900]).shape == (900, 900)


def test_the_edge_of_a_basin_is_closed(case):
    """Every corner has an even number of ends of lines."""
    mask = np.zeros((4, 5), dtype=bool)
    mask[1:3, 1:4] = True
    mask[1, 1] = False
    drawn_ = figures._Map(case.grid, case.grid.cols)      # a unit for a cell
    lines = re.findall(r"M([\d.]+) ([\d.]+)L([\d.]+) ([\d.]+)",
                       drawn_.outline(mask))
    assert len(lines) == 6              # an L has six sides
    lengths = [abs(float(u) - float(x)) + abs(float(v) - float(y))
               for x, y, u, v in lines]
    assert sum(lengths) == 10           # as many as the cells have there
    ends = [p for x, y, u, v in lines for p in ((x, y), (u, v))]
    assert all(ends.count(end) == 2 for end in ends)


def test_light_comes_from_the_north_west():
    rows, cols = np.mgrid[0:9, 0:9].astype(float)
    towards = figures._shade(rows + cols, 1, 1)     # rises to the south-east
    away = figures._shade(-rows - cols, 1, 1)
    flat = figures._shade(0 * rows, 1, 1)
    assert towards.mean() > flat.mean() > away.mean()
    assert np.isnan(figures._shade(np.where(rows > 3, rows, np.nan), 1, 1)
                    [:4]).all()


@pytest.mark.parametrize("km, length", [
    (2.4, 0.2), (2.6, 0.5), (27, 5), (5.1, 1), (99, 10), (0.4, 0.05)])
def test_the_scale_bar_is_a_round_length(case, km, length):
    grid = replace(case.grid, dx=km * 1000 / case.grid.cols)
    drawn_ = figures._Map(grid, 780)
    text = drawn_.scale_bar(10)
    assert f"{length:g} km, north is up" in text
    wide = float(re.search(r"v4h([\d.]+)v-4", text)[1])
    assert wide / drawn_.width == pytest.approx(length / km, abs=0.001)


def test_a_map_of_each_class(case):
    inside = case.fields["basin_mask"].values == 1
    values = case.fields["soil_class"].values
    values[:] = 1
    values[:, :40] = 3
    svg = figures.class_maps(case, "soil_class", ["sand", "clay", "loam"])
    cells = [(values[inside] == i).sum() for i in (1, 3)]
    named = [text for text in words(svg) if "%" not in text]
    order = ["sand", "loam"] if cells[0] > cells[1] else ["loam", "sand"]
    assert named == order               # clay is nowhere
    for name, colors in zip(order, pictures(svg)):
        blue = (colors == (0x23, 0x70, 0xcd, 255)).all(axis=2)
        here = values == (1 if name == "sand" else 3)
        assert (blue == (here & inside)).all()
        assert (colors[~inside][:, 3] == 0).all()
    assert sum(float(text.split("%")[0]) for text in words(svg)
               if "%" in text) == pytest.approx(100, abs=0.11)


def test_only_so_many_classes_have_a_map(case):
    values = case.fields["soil_class"].values
    values[:] = np.arange(values.shape[1]) // 9 + 1
    names = [f"class {n}" for n in range(1, values.max() + 1)]
    svg = figures.class_maps(case, "soil_class", names, most=5)
    assert len(pictures(svg)) == 5
    inside = case.fields["basin_mask"].values == 1
    cells = np.bincount(values[inside], minlength=len(names) + 1)[1:]
    assert [text for text in words(svg) if "%" not in text] == [
        names[i] for i in np.argsort(-cells, kind="stable")[:5]]


def test_a_map_of_a_number(case):
    inside = case.fields["basin_mask"].values == 1
    values = case.fields["soil_depth"].values
    svg = figures.depth_map(case, "soil_depth", "m")
    colors, = pictures(svg)
    ramp = [tuple(int(c[i:i + 2], 16) for i in (1, 3, 5))
            for c in figures.RAMP]
    level = np.array([ramp.index(tuple(c)) for c in colors[inside][:, :3]])
    order = np.argsort(values[inside])
    assert (np.diff(level[order]) >= 0).all()       # darker where deeper
    assert level.min() == 0 and level.max() == len(ramp) - 1
    assert {f"{values[inside].min():.2f}", f"{values[inside].max():.2f}",
            "m"} <= set(words(svg))
    # one number in every cell needs no scale, and is no error
    case.fields["soil_depth"].values[:] = 2
    figures.depth_map(case, "soil_depth", "m")


# -------------------------------- charts -------------------------------
@pytest.mark.parametrize("low, high, marks", [
    (0, 389.6, [0, 100, 200, 300, 400]), (0, 0.16, [0, .05, .1, .15, .2]),
    (-8.8, 14.6, [-10, -5, 0, 5, 10, 15]), (0, 0, [0, .2, .4, .6, .8, 1]),
    (0, 12, [0, 2.5, 5, 7.5, 10, 12.5]),
    (0, 1000, [0, 200, 400, 600, 800, 1000]),
    # nearly nothing: the axis is as long as for 0.0002
    (0, 9.3e-22, [0, .00005, .0001, .00015, .0002]),
    (0, 0.0002, [0, .00005, .0001, .00015, .0002]),
    (0, 0.00021, [0, .00005, .0001, .00015, .0002, .00025]),
    (-3e-9, 0, [-.00005, 0, .00005, .0001, .00015, .0002]),
    (5, 5.0000001, [5, 5.00005, 5.0001, 5.00015, 5.0002])])
def test_the_marks_of_an_axis_are_round(low, high, marks):
    assert figures.ticks(low, high) == marks


def heights(svg):
    """Of the columns of a chart, in units of its axis."""
    found = drawn(svg)
    lines = sorted({float(re.match(r"M\S+ (\S+)h", item.get("d"))[1])
                    for item in found["path"] if item.get("d").count("h") == 1
                    and "V" not in item.get("d")})
    numbers = sorted((float(text) for text in words(svg)
                      if re.fullmatch(r"-?[\d.]+", text)
                      and not re.fullmatch(r"(19|20)\d\d", text)),
                     reverse=True)
    unit = (numbers[0] - numbers[-1]) / (lines[-1] - lines[0])
    base = lines[0] + numbers[0] / unit
    made = []
    for item in found["path"]:
        if len(item):
            start, top, bow = re.match(
                r"M\S+ (\S+)V(\S+)q0 (\S+)", item.get("d")).groups()
            assert float(start) == pytest.approx(base, abs=0.1)
            high, corner = base - float(top) - float(bow), base - float(top)
            assert abs(corner) <= abs(high) + 0.1       # it ends there
            made.append(high * unit)
    return made


def test_columns_are_as_high_as_their_numbers():
    months = [datetime(2016, 11, 1), datetime(2016, 12, 1),
              datetime(2017, 1, 1), datetime(2017, 2, 1)]
    values = [4.0, -8.8, 14.6, 0.0]
    svg = figures.columns(months, values, "degC", "#64748b", "Heat")
    assert heights(svg) == pytest.approx(values, abs=0.03)
    assert [item.text for item in drawn(svg)["title"]] == [
        "November 2016: 4.0 degC", "December 2016: -8.8 degC",
        "January 2017: 14.6 degC", "February 2017: 0.0 degC"]
    assert {"Nov", "Dec", "Jan", "Feb", "2016", "2017"} <= set(words(svg))


def test_columns_stand_on_zero():
    """Also where the smallest number is far above it."""
    months = [datetime(2016, 11, 1), datetime(2016, 12, 1)]
    svg = figures.columns(months, [95.0, 101.0], "mm", "#64748b", "Rain")
    assert heights(svg) == pytest.approx([95, 101], abs=0.3)
    assert "0" in words(svg)


def test_what_is_drawn_together_differs_in_color():
    assert len({*figures.SERIES.values(), figures.OTHERS,
                figures.WEATHER}) == 4


def test_the_names_of_many_months_are_thinned_out():
    months = list(pd.date_range("2016-01-01", periods=60, freq="MS"))
    svg = figures.columns(months, np.ones(60), "mm", "#64748b", "Rain")
    named = [text for text in words(svg) if text.isalpha() and text != "mm"]
    assert set(named) < {f"{month:%b}" for month in months}
    assert [text for text in words(svg) if text.startswith("20")] == [
        "2016", "2017", "2018", "2019", "2020"]


def test_lines_break_where_a_day_is_not_known():
    days = pd.date_range("2016-10-01", periods=6)
    svg = figures.lines(days, [
        ("the other & more", "#00b894", [1, 2, 3, 4, 5, 6]),
        ("DHSVM", "#257de0", [0, 5, np.nan, np.nan, 5, 10])], "m3/s", "Flow")
    whole, broken = (item.get("d") for item in drawn(svg)["path"]
                     if len(item))
    assert whole.count("M") == 1 and whole.count("L") == 5
    assert broken.count("M") == 2 and broken.count("L") == 2
    assert {"the other & more", "DHSVM", "m3/s", "Oct", "2016"} <= \
        set(words(svg))
    # the highest number is at the top of the axis, 0 at its foot
    y = [float(v) for v in re.findall(r"[ML]\S+ (\S+?)(?=[ML]|$)", broken)]
    assert y == [278, 163, 163, 48]


@pytest.mark.parametrize("most", [
    0, 9.3e-22, 2.6e-12, 4e-7, 3.1e-5, 1.2e-4, 2.4e-4, 1.2e-3, 0.07, 12400])
def test_the_numbers_of_an_axis_differ_and_have_room(most):
    """Also where next to nothing flows, as in the first days after a cold
    start. With more than seven characters a number would be cut at the edge
    of the figure."""
    days = pd.date_range("2019-10-02", periods=3)
    svg = figures.lines(days, [("DHSVM", "#257de0", [most, most / 2, 0])],
                        "m3/s", "Flow")
    numbers = [item.text for item in drawn(svg)["text"]
               if item.get("text-anchor") == "end" and item.text != "m3/s"]
    assert len(numbers) == len({*numbers}) > 4 and float(numbers[0]) == 0
    assert max(map(len, numbers)) <= 7
    # the highest day is no higher than the axis
    curve, = (item.get("d") for item in drawn(svg)["path"] if len(item))
    y = [float(v) for v in re.findall(r"[ML]\S+ (\S+?)(?=[ML]|$)", curve)]
    assert 48 <= y[0] <= y[1] <= y[2] == 278


def test_days_that_are_not_whole_have_no_mean():
    index = pd.date_range("2016-10-01 12:00", "2016-10-05 05:00", freq="h")
    flow = pd.Series(1.0, index)
    flow.iloc[40] = np.nan              # on October 3
    found = figures.daily(flow, timedelta(hours=1))
    assert found.index[0] == pd.Timestamp("2016-10-01")
    assert [None if v != v else v for v in found] == [None, 24, None, 24,
                                                      None]
    three = pd.Series(2.0, pd.date_range("2016-10-01", periods=16,
                                         freq="3h"))
    assert list(figures.daily(three, timedelta(hours=3))) == [16, 16]
    # a run that was stopped after a step has no day
    one = figures.daily(three[:1], timedelta(hours=3))
    assert len(one) == 1 and one.isna().all()


def test_a_figure_says_what_there_is_to_see():
    made = figures.figure("<svg/>", "a < b")
    assert made == \
        "<figure><svg/><figcaption>a &lt; b</figcaption></figure>"
