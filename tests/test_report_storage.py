"""How far the sums are off in which DHSVM adds up the water of a basin
(casewright/report/storage.py). What they are held against is added up as in
the source of DHSVM, line by line, or by hand."""

import re
from datetime import datetime

import numpy as np
import pytest
from report_case import F, added_up, ground, shape_of, steps

from casewright.report.runs import read_input
from casewright.report.storage import FIRST, LAST, Rounding, rounding

BEGIN, END = datetime(2019, 10, 1), datetime(2019, 10, 8, 6)
INPUT = """# Input of DHSVM for a test
[AREA]
Number of Rows = {rows}
Number of Columns = {cols}
Grid Spacing = 30    # m
[TERRAIN]
Basin Mask File = input/mask.bin
[ROUTING]
Stream Map File = input/stream.map.dat
[SOILS]
Soil Map File = input/soil.bin
Soil Depth File = input/depth.bin
Porosity 1 = 0.5 0.5 0.4
Wilting Point 1 = 0.05 0.1 0.15
Porosity 2 = 0.45 0.4 0.35
Wilting Point 2 = 0.2 0.1 0.05
[VEGETATION]
Vegetation Map File = input/plants.bin
Overstory Present 1 = TRUE
Understory Present 1 = TRUE
Root Zone Depths 1 = 0.1 0.3 0.6
Overstory Present 2 = FALSE
Understory Present 2 = TRUE
Root Zone Depths 2 = 0.1 0.2 0.3
Overstory Present 3 = FALSE
Understory Present 3 = FALSE
Root Zone Depths 3 = 0.05 0.1 0.15
"""
CHANNELS = """#  Col   Row    ID     Length  CutDepth     Width     Aspect
{}
"""


def basin(folder, soil, plants, depth, inside=None, channels="0 0 1 0 0 0 90"):
    """The input of DHSVM for these maps."""
    soil = np.asarray(soil, "u1")
    for name in ("input", "state", "output"):
        (folder / name).mkdir(parents=True)
    (folder / "INPUT").write_text(INPUT.format(
        rows=soil.shape[0], cols=soil.shape[1]))
    (folder / "input" / "stream.map.dat").write_text(
        CHANNELS.format(channels))
    for name, values, kind in (
            ("soil", soil, "u1"), ("plants", plants, "u1"),
            ("depth", depth, "<f4"),
            ("mask", np.ones(soil.shape) if inside is None else inside,
             "u1")):
        np.broadcast_to(values, soil.shape).astype(kind).tofile(
            folder / "input" / f"{name}.bin")
    return folder


def state(folder, place, moist, ponds=0, snow=0, rain=(0, 0), held=(0, 0)):
    """The states at the start or at the end: the moisture of the soil, water
    on the ground and in the snow, and rain and snow on the plants, m."""
    shape = shape_of(folder)
    stamp = f"{BEGIN if place == 'state' else END:%m.%d.%Y.%H.%M.%S}"

    def write(kind, maps):
        np.array([np.broadcast_to(values, shape) for values in maps],
                 "<f4").tofile(folder / place / f"{kind}.State.{stamp}.bin")
    write("Soil", [*moist, 11, 12, 13, 14, 15, ponds])
    write("Snow", [1, 2, snow, 4, 5, 6, 7, 8])
    write("Interception", [*rain, *held, 3])


def seen(folder, first, last, moves=0.0):
    """The Rounding of a run whose balance has these two sums, mm."""
    steps(folder / "output" / "Mass.Balance", [0.5, moves / 1000])
    return rounding(folder, read_input(folder / "INPUT"),
                    {FIRST: round(first, 3), LAST: round(last, 3)}, BEGIN, END)


def one_cell(folder, soil=1, plants=1, depth=2.0, **more):
    return basin(folder, [[soil]], [[plants]], depth, **more)


# -------------------------------- the sums -----------------------------
def test_the_sums_of_many_cells(tmp_path):
    """As DHSVM adds them up both are off, each by its own number."""
    dice = np.random.default_rng(3)
    shape = 150, 180
    inside = np.hypot(*(np.indices(shape) - np.array(shape)[:, None, None]
                        / 2)) < 85
    folder = basin(
        tmp_path, dice.integers(1, 3, shape), dice.integers(1, 4, shape),
        dice.uniform(1.2, 3.5, shape), inside, "\n".join(
            f"{col} {row} 7 {length:.4f} {cut:.4f} {width:.4f} 90 SINK"
            for col, row, length, cut, width in zip(
                dice.integers(40, 140, 900), dice.integers(30, 120, 900),
                *dice.uniform((5,), (45,), (1, 900)),
                *dice.uniform((0,), (4,), (1, 900)),
                *dice.uniform((0,), (3,), (1, 900)))))
    cells = ground(folder)
    assert len(cells) == inside.sum() > 20_000
    # the soil of a cold start, the same in every cell, and another one
    dry = np.array([0.27, 0.35, 0.35, 0.35])[:, None, None] * np.ones(shape)
    wet = dice.uniform(0.2, 0.34, (4, *shape))
    sums = []
    for place, moist in ("state", dry), ("output", wet):
        moist = np.where(inside, moist, -9999).astype("f4")
        state(folder, place, moist)
        sums.append([1000 * float(total) / len(cells)
                     for total in added_up(cells, moist)])
    (short, exact), (last, there) = sums
    found = seen(folder, short, last + 0.05, 0.05)
    assert not found.unknown and found.cells == len(cells)
    assert found.start == pytest.approx(short - exact, abs=2e-4)
    assert found.end == pytest.approx(last - there, abs=2e-4)
    assert found.change == found.end - found.start
    assert abs(found.start) > 0.2 and abs(found.change) > 0.2
    assert abs(found.start) + abs(found.end) < found.most


def test_all_that_is_in_the_sum(tmp_path):
    """The water in the snow, on the plants and on the ground too, each in a
    number of its own."""
    dice, shape = np.random.default_rng(4), (90, 100)
    folder = basin(tmp_path, np.ones(shape), 1, 2.0)
    moist = np.full((4, *shape), F(0.3))
    snow, ponds = np.full(shape, F(0.777)), np.full(shape, F(0.0123))
    rain, held = dice.uniform(0, 0.02, (2, 2, *shape)).astype("f4")
    state(folder, "state", moist)
    state(folder, "output", moist, ponds, snow, rain, held)
    totals, exact = [F(0)] * 3, 0.0
    for row, col in np.ndindex(shape):
        totals[0] += snow[row, col]
        totals[1] += ponds[row, col]
        for layer in range(2):
            totals[2] += rain[layer, row, col] + held[layer, row, col]
        exact += float(snow[row, col]) + float(ponds[row, col]) + sum(
            map(float, (*rain[:, row, col], *held[:, row, col])))
    soil = [float(total) for total in added_up(ground(folder), moist)]
    short, long, first, still = (1000 * total / 9000 for total in (
        soil[0] + sum(map(float, totals)), soil[1] + exact, *soil))
    found = seen(folder, first, short)
    assert not found.unknown
    assert found.start == pytest.approx(first - still, abs=1e-4)
    assert found.end == pytest.approx(short - long, abs=1e-4)
    assert abs(found.end - found.start) > 0.02


@pytest.mark.parametrize("longer, mended", [
    ("", False), ("soil", True), ("soil snow", True),
    # one that nobody made. Its sum is none of the three
    ("snow", None)])
def test_a_dhsvm_with_more_digits(tmp_path, longer, mended):
    """One in which somebody made the sum of the soil or all sums 8 bytes
    long. What it says is off by less then, or by nothing."""
    shape = 100, 120
    folder = basin(tmp_path, np.ones(shape), 1, 2.0)
    moist, snow = np.full((4, *shape), F(0.3)), np.full(shape, F(1.6))
    state(folder, "state", moist)
    state(folder, "output", moist, snow=snow)
    short, long = added_up(ground(folder), moist)
    pack = F(0)
    for value in snow.ravel():
        pack += value
    of_soil = float(long if "soil" in longer else short) / 12
    of_snow = 1000 * float(snow[0, 0]) if "snow" in longer else \
        float(pack) / 12
    found = seen(folder, of_soil, of_soil + of_snow)
    if mended is None:
        assert found.unknown == (
            "by the states of the end the basin holds "
            f"{float(short + pack) / 12:,.3f} mm, and by the balance "
            f"{of_soil + of_snow:,.3f} mm")
        return
    assert not found.unknown and found.mended is mended
    assert found.start == pytest.approx(of_soil - float(long) / 12, abs=1e-3)
    assert found.end - found.start == pytest.approx(
        of_snow - 1000 * float(snow[0, 0]), abs=1e-3)
    # and the published one is off by much more than what is printed
    assert abs(short - long) / 12 > 0.1
    assert abs(float(pack) / 12 - 1000 * float(snow[0, 0])) > 0.1
    # a sum that is the same either way does not say it. The other one does
    state(folder, "output", 0 * moist)
    found = seen(folder, of_soil, 0)
    assert found.end == 0 and found.mended is mended


def water(folder, end=None):
    """What there is at the start in the cells of a basin, mm, as the module
    finds it: it does not agree with 0 mm, and says with what."""
    state(folder, "output", [0, 0, 0, 0]) if end is None else end()
    said = seen(folder, 0, 0).unknown
    return float(re.match(r"by the states of the (?:start|end) the basin "
                          r"holds (\S+) mm, and by the balance 0.000 mm",
                          said)[1].replace(",", ""))


@pytest.mark.parametrize("channels, thick", [
    ("0 0 1 0 0 0 90", (0.1, 0.3, 0.6, 1.0)),
    # 90 of 900 m2 down to 0.3 m, into the second layer
    ("0 0 1 30 0.3 3 90", (0.09, 0.28, 0.6, 1.0)),
    # through all of them
    ("0 0 1 30 1.5 3 90", (0.09, 0.27, 0.54, 0.95)),
    # to the ground of a layer and not below it
    ("0 0 1 30 0.4 3 90", (0.09, 0.27, 0.6, 1.0)),
    # two of them are one of 40 m, 0.7 m deep, and take 100 m2
    ("0 0 1 30 0.5 3 90\n0 0 2 10 1.3 1 45",
     (0.1 * 8 / 9, 0.3 * 8 / 9, 0.6 - 0.3 / 9, 1.0)),
    # one that is cut below the soil ends at 95% of it
    ("0 0 1 30 2.4 3 90", (0.09, 0.27, 0.54, 1 - 0.09)),
    # and one that is cut deeper than that and not below it where it is cut
    ("0 0 1 30 1.98 3 90", (0.09, 0.27, 0.54, 1 - 0.098)),
    # and that comes before the mean of the cuts: 1.9 and 0.1 m are 1.0 m
    ("0 0 1 30 9.9 1.5 90 SINK\n0 0 2 30 0.1 1.5 45",
     (0.09, 0.27, 0.54, 1.0))])
def test_what_a_channel_takes_from_the_soil(tmp_path, channels, thick):
    folder = one_cell(tmp_path, channels=channels)
    moist = [0.2, 0.3, 0.35, 0.4]
    state(folder, "state", moist)
    assert water(folder) == pytest.approx(1000 * np.dot(moist, thick),
                                          abs=1e-3)
    assert [float(m) * float(share) for m, share in ground(folder)[0][2]] \
        == pytest.approx(thick, abs=1e-6)       # and so has the reference


@pytest.mark.parametrize("moist, begins", [
    ((0.2, 0.3, 0.35, 0.4), (0.2, 0.3, 0.35, 0.4)),
    # drier than the wilting point of the lowest root zone, 0.15, also where
    # that is not the one of the layer
    ((0.07, 0.12, 0.3, 0.3), (0.15, 0.15, 0.3, 0.3)),
    # less than nothing. Nothing makes up for it below the roots
    ((-9999, -0.1, 0.3, -9999), (0.15, 0.15, 0.3, 0)),
    ((0.2, 0.3, 0.35, 0.01), (0.2, 0.3, 0.35, 0.01)),
    # 1 m below the roots, with pores of 0.4: 0.03 m go up into 0.6 m
    ((0.2, 0.3, 0.3, 0.43), (0.2, 0.3, 0.35, 0.4)),
    # 0.12 m: 0.06 fill that layer, and the others go into the next
    ((0.2, 0.2, 0.3, 0.52), (0.2, 0.4, 0.4, 0.4)),
    # and what the uppermost cannot hold comes out and is gone
    ((0.4, 0.5, 0.4, 0.45), (0.5, 0.5, 0.4, 0.4)),
    # no water goes up where the soil below the roots has room
    ((0.7, 0.3, 0.6, 0.39), (0.7, 0.3, 0.6, 0.39))])
def test_what_dhsvm_makes_of_a_state(tmp_path, moist, begins):
    folder = one_cell(tmp_path)
    state(folder, "state", moist)
    assert water(folder) == pytest.approx(
        1000 * np.dot(begins, (0.1, 0.3, 0.6, 1.0)), abs=1e-3)


def test_no_soil_below_the_roots(tmp_path):
    """Where it ends with them, nothing can go up from there."""
    folder = one_cell(tmp_path, depth=1.0)
    state(folder, "state", [0.2, 0.3, 0.4, 0.5])
    assert water(folder) == pytest.approx(20 + 90 + 240, abs=1e-3)


def test_a_state_at_the_end_is_what_dhsvm_had(tmp_path):
    """It is not changed: DHSVM added up what it wrote there."""
    folder = one_cell(tmp_path)
    state(folder, "state", [0, 0, 0, 0])
    state(folder, "output", [0.01, 0.3, 0.6, -0.1])
    found = seen(folder, 1000 * 0.15, 1000 * (0.001 + 0.09 + 0.36 - 0.1))
    assert not found.unknown


@pytest.mark.parametrize("plants, rain, held, there", [
    (1, (0.003, 0.002), (0.02, 0.01), 35),
    # the class has one layer or none, and the file has -9999 or the water
    # of other plants there
    (2, (0.003, -9999), (0.02, -9999), 23), (2, (0.003, 5), (0.02, 6), 23),
    (3, (1, 2), (3, 4), 0),
    (1, (-0.5, 0.002), (0.02, -9999), 22)])
def test_water_on_the_plants(tmp_path, plants, rain, held, there):
    folder = one_cell(tmp_path, plants=plants, depth=1.5)
    state(folder, "state", [0.2] * 4, rain=rain, held=held)
    assert water(folder) == pytest.approx(300 + there, abs=1e-3)


# ------------------------------ nobody can say -------------------------
@pytest.fixture
def run(tmp_path):
    """A run of a cell with 600 mm in its soil, at the end with 0.5 mm that
    are on their way to the next."""
    folder = one_cell(tmp_path)
    for place in "state", "output":
        state(folder, place, [0.3] * 4)
    assert seen(folder, 600, 600.5, 0.5) == Rounding(
        1, pytest.approx(0, abs=1e-4), pytest.approx(0, abs=1e-4),
        pytest.approx(5 * 1000 * 2.0 ** -24))
    return folder


@pytest.mark.parametrize("first, last, why", [
    (600.009, 600.491, ""),
    (600.02, 600.5, "by the states of the start the basin holds 600.000 mm, "
     "and by the balance 600.020 mm"),
    (600, 1600.48, "by the states of the end the basin holds 600.500 mm, and "
     "by the balance 1,600.480 mm"),
    (0, 0, "by the states of the start the basin holds 600.000 mm, and by the "
     "balance 0.000 mm and by the states of the end the basin holds 600.500 "
     "mm, and by the balance 0.000 mm"),
    (np.nan, 600.5, "its balance does not have the sum at the start")])
def test_states_that_are_not_those_of_the_balance(run, first, last, why):
    found = seen(run, first, last, 0.5)
    assert found.unknown == why
    assert (found.start is None, found.end is None) == (
        "start" in why, "end" in why)
    # how far both can be off is no number then, and is not told
    assert (found.most is None) == (first != first)


def test_a_state_without_a_number(run):
    """DHSVM goes on with it, and with a sum that is none."""
    state(run, "output", [0.3, np.nan, 0.3, 0.3])
    assert seen(run, 600, 600.5, 0.5).unknown == (
        "by the states of the end the basin holds nan mm, and by the balance "
        "600.500 mm")


def test_a_channel_outside_the_grid(run):
    path = run / "input" / "stream.map.dat"
    path.write_text(path.read_text() + "0 1 2 30 0.5 3 90\n")
    found = seen(run, 600, 600.5, 0.5)
    assert found == Rounding(unknown="the maps and tables of its input do not "
                             "go together")


def test_a_last_step_that_is_cut(run):
    """As in a file that somebody copied while DHSVM wrote it."""
    path = run / "output" / "Mass.Balance"
    path.write_text(path.read_text() + "10/08/2019-06:00:00 0 0 0 0 0")
    sums = {FIRST: 600.0, LAST: 600.5}
    found = rounding(run, read_input(run / "INPUT"), sums, BEGIN, END)
    assert found.unknown == "Mass.Balance does not have SatFlow of the last " \
        "step"


@pytest.mark.parametrize("place, name, why", [
    ("state", "Soil", "Soil.State of the start is not there"),
    ("output", "Soil", "Soil.State of the end is not there"),
    ("output", "Snow", "Snow.State of the end is not there"),
    ("state", "Interception", "Interception.State of the start is not there"),
    ("output", "Mass", "Mass.Balance does not have SatFlow of the last step"),
    ("input", "depth", "depth.bin cannot be read"),
    ("input", "mask", "mask.bin cannot be read"),
    ("input", "stream", "stream.map.dat cannot be read")])
def test_files_that_are_not_there(run, place, name, why):
    path, = (run / place).glob(f"{name}*")
    kept = path.read_bytes()
    entries, sums = read_input(run / "INPUT"), {FIRST: 600.0, LAST: 600.5}
    path.unlink()
    found = rounding(run, entries, sums, BEGIN, END)
    assert found.unknown == why
    assert (found.most is None) == (found.cells is None) == (place == "input")
    # and those that are cut, empty or something else
    for content in (b"", kept[:60] if name in ("Mass", "stream")
                    else kept[:-1], kept[:len(kept) // 2], b"\xff\xfe" * 9):
        path.write_bytes(content)
        found = rounding(run, entries, sums, BEGIN, END)
        assert found.unknown and found.unknown in {
            why, "the states of the start have other maps than this case",
            "the states of the end have other maps than this case",
            "the maps and tables of its input do not go together"}


def test_an_input_that_lacks_a_line(run):
    """Whichever it is, nobody can say, and the report goes on."""
    sums = {FIRST: 600.0, LAST: 600.5}
    entries = read_input(run / "INPUT")
    assert not rounding(run, entries, sums, BEGIN, END).unknown
    needed = 0
    for item in entries:
        found = rounding(run, [other for other in entries if other != item],
                         sums, BEGIN, END)
        assert found.unknown in (
            "", "the maps and tables of its input do not go together")
        needed += bool(found.unknown)
    # not those of the classes that no cell has: 2 of soil, 2 of 3 of plants
    assert needed == len(entries) - 2 - 2 * 3
    assert rounding(run, entries, {}, BEGIN, END).unknown == (
        "its balance does not have the sum at the start and its balance does "
        "not have the sum at the end")


def test_how_far_two_sums_can_be_off(tmp_path):
    """Each layer of each cell by half of a step between two numbers of 4
    bytes, where the sum has its end."""
    folder = basin(tmp_path, np.ones((100, 200)), 1, 2.0)
    for place in "state", "output":
        state(folder, place, [0.3] * 4)
    # near 12,000 m, between 2**13 and 2**14, where a step is 2**-10 m
    said = float(added_up(ground(folder), np.full((4, 100, 200), F(0.3)))[0]
                 ) / 20
    found = seen(folder, said, said)
    assert not found.unknown and found.most == pytest.approx(
        2 * 5 * 1000 * 2.0 ** -11)
    assert found.start == found.end == pytest.approx(said - 600, abs=1e-3)
    assert 0.2 < abs(found.start) < found.most / 2
