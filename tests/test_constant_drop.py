"""The constant drop test: streams by their order, their drops, and t."""

import csv
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest
from scipy.stats import ttest_ind
from test_dhsvm_input import built  # noqa: F401  a fixture

from casewright import constant_drop
from casewright.constant_drop import DropTest, Drops, divide, streams
from casewright.standard_case import (CASE, Field, Network, Parameter,
                                      read_case)

TAUDEM = Path(__file__).parent / "fixtures" / "taudem" / "camp_branch.txt"
ARROWS = {">": 1, "\\": 2, "v": 4, "/": 8, "<": 16, "`": 32, "^": 64,
          "'": 128}


def drawn(*rows):
    """A network from a drawing in which every arrow is a cell of a channel
    and says where it drains: (to, how many of them drain through each cell,
    channels)."""
    codes = np.array([[ARROWS.get(mark, 0) for mark in row] for row in rows])
    channels = codes > 0
    to = constant_drop.downstream(codes, channels)
    drains = np.zeros(codes.size)
    for cell in np.flatnonzero(channels):
        while cell >= 0:
            drains[cell] += 1
            cell = to[cell]
    return to, drains, channels.ravel()


def orders(*rows):
    """The streams of a drawing, with a cell as (row, column)."""
    wide = len(rows[0])
    return sorted((order, divmod(first, wide),
                   None if end < 0 else divmod(end, wide))
                  for order, first, end in streams(*drawn(*rows)))


# ------------------------------- streams -------------------------------
def test_a_channel_alone_is_one_stream_that_leaves():
    assert orders(">>>v",
                  "...v") == [(1, (0, 0), None)]


def test_two_of_the_same_order_make_one_of_the_next():
    assert orders(">v<",
                  ".v.",
                  ".v.") == [(1, (0, 0), (0, 1)), (1, (0, 2), (0, 1)),
                             (2, (0, 1), None)]


def test_a_smaller_stream_does_not_cut_a_larger_one():
    """The earlier pipeline took each link between two confluences for a
    stream. Here that gives two of order 2 where there is one."""
    assert orders(">v<..",
                  ".v...",
                  ".v<<.",
                  ".v...",
                  ".>>v<",
                  "...v.",
                  "...v.") == [
        (1, (0, 0), (0, 1)), (1, (0, 2), (0, 1)), (1, (2, 3), (2, 1)),
        (1, (4, 4), (4, 3)), (2, (0, 1), None)]


def test_three_that_meet_in_one_cell():
    alike = orders("\\v/",
                   ".v.",
                   ".v.")
    assert alike == [(1, (0, 0), (1, 1)), (1, (0, 1), (1, 1)),
                     (1, (0, 2), (1, 1)), (2, (1, 1), None)]
    # one of order 2 with two of order 1: it goes on
    assert orders(">v<..",
                  ".>v<.",
                  "..v..") == [
        (1, (0, 0), (0, 1)), (1, (0, 2), (0, 1)), (1, (1, 3), (1, 2)),
        (2, (0, 1), None)]
    assert orders(".>v<.",
                  ".\\v/.",
                  "..v..",
                  "..v..")[-1] == (2, (0, 2), None)


def test_two_of_order_2_make_one_of_order_3():
    found = orders(">v<.>v<",
                   ".>>v<<.",
                   "...v...")
    assert [order for order, *_ in found] == [1, 1, 1, 1, 2, 2, 3]
    assert found[4:] == [(2, (0, 1), (1, 3)), (2, (0, 5), (1, 3)),
                         (3, (1, 3), None)]


def test_two_pairs_that_meet_in_one_cell():
    """Two of order 1 from the east and the north, and two of order 2. TauDEM
    5.3.8 makes this cell one of order 2, because it sees the two of order 1
    first."""
    assert orders(".v.v.",
                  ">>>v<",
                  ".>'v.",
                  "..^v.") == [
        (1, (0, 1), (1, 1)), (1, (0, 3), (1, 3)), (1, (1, 0), (1, 1)),
        (1, (1, 4), (1, 3)), (1, (2, 1), (2, 2)), (1, (3, 2), (2, 2)),
        (2, (1, 1), (1, 3)), (2, (2, 2), (1, 3)), (3, (1, 3), None)]


def test_two_outlets_and_a_channel_that_ends_on_the_ground():
    # the second one drains to a cell that is no channel
    assert orders("v..>>.",
                  "v.....") == [(1, (0, 0), None), (1, (0, 3), None)]


def test_two_that_meet_in_the_first_cell_of_the_grid():
    drawing = "<<", "^."
    assert orders(*drawing) == [
        (1, (0, 1), (0, 0)), (1, (1, 0), (0, 0)), (2, (0, 0), None)]
    to, drains, channels = drawn(*drawing)
    test = constant_drop.drop_test(to, drains, np.array([1.0, 3, 6, 0]),
                                   channels, 1.0)
    assert sorted(test.first) == [2, 5] and test.higher.size == 0


def test_directions_that_leave_the_basin():
    inside = np.array([[True, True], [True, False]])
    to = constant_drop.downstream(np.array([[1, 4], [128, 1]]), inside)
    assert to.tolist() == [1, -1, 1, -1]
    # and one that leaves the grid, one without a direction, one without data
    to = constant_drop.downstream(np.array([[64, 0, 255]]),
                                  np.ones((1, 3), dtype=bool))
    assert to.tolist() == [-1, -1, -1]
    # on every side of the grid
    for code in ARROWS.values():
        assert constant_drop.downstream(np.array([[code]]), np.array(
            [[True]])).tolist() == [-1]


# --------------------------------- drops -------------------------------
def test_the_drop_of_a_stream_is_that_to_the_cell_of_the_other_one():
    network = drawn(">v<...",
                    ".v.v<.",
                    ".>>v..",
                    "...v<.",
                    "...v..")
    height = np.zeros(30)
    for (row, col), metres in {(0, 0): 50, (0, 2): 44, (0, 1): 40,
                               (1, 4): 39, (2, 3): 30, (3, 4): 35,
                               (3, 3): 27, (4, 3): 1}.items():
        height[6 * row + col] = metres
    test = constant_drop.drop_test(*network[:2], height, network[2], 1.0)
    # the two of order 1 at the top, then the one from the right, and the
    # last one, which joins the stream of order 2
    assert sorted(test.first) == [4, 8, 9, 10]
    # that one leaves: how far it falls is not known
    assert test.higher.size == 0
    assert test.streams == (4, 0) and not test.enough
    assert test.means[0] == 7.75 and np.isnan(test.means[1])
    assert np.isnan(test.t) and not test.passes


def test_one_stream_of_each_order_says_nothing():
    test = DropTest(1.0, np.array([1.0]), np.array([2.0]))
    assert np.isnan(test.chance) and np.isnan(test.t) and not test.enough
    assert not np.isnan(replace(test, first=np.array([1.0, 1.5])).t)
    assert [DropTest(1.0, np.ones(n), np.ones(m)).enough
            for n, m in ((5, 5), (4, 9), (9, 4))] == [True, False, False]


@pytest.mark.parametrize("n, m", [(5, 5), (20, 8), (257, 61)])
def test_t_is_that_of_student_with_one_variance(n, m):
    draw = np.random.default_rng(n)
    test = DropTest(1.0, draw.gamma(2, 40, n), draw.gamma(2, 60, m))
    known = ttest_ind(test.first, test.higher, equal_var=True).statistic
    assert test.t == pytest.approx(known, rel=1e-12)
    assert test.t < 0                   # order 1 falls less
    assert test.passes == (abs(known) < 2)
    first, higher = test.means
    assert test.chance == pytest.approx(2 * (first - higher) / known)
    # with the means that far apart t is 2, and that is no pass
    away = replace(test, higher=test.higher - higher + first + test.chance)
    assert away.t == pytest.approx(-2)


def test_the_limit_is_no_pass():
    # means 0 and 2, and a variance that makes the standard error 1
    first = np.array([-1.0, 1.0] * 4)
    higher = 2 + first
    scale = 2 / DropTest(1.0, first, higher).chance
    test = DropTest(1.0, first * scale, 2 + first * scale)
    assert test.t == pytest.approx(-2)
    below, above = (replace(test, higher=test.higher + more)
                    for more in (-1e-6, 1e-6))
    assert below.passes and not above.passes
    # and one that is 2 to the last digit: the error of the two means is 5
    just = DropTest(1.0, np.array([-3.0, 3]), np.array([6.0, 14]))
    assert just.t == -2 and not just.passes


def test_groups_without_any_variance():
    def flat(first, higher):
        return DropTest(1.0, np.full(5, first), np.full(6, higher))
    assert flat(3.0, 3.0).t == 0 and flat(3.0, 3.0).passes
    assert flat(2.0, 3.0).t == -np.inf and not flat(2.0, 3.0).passes


def test_few_streams_are_those_with_which_much_is_chance():
    spread = np.array([-1.0, 1.0] * 4)
    first = 10 + spread
    test = DropTest(1.0, first, first)
    assert test.chance == pytest.approx(2 * np.sqrt(16 / 14 * 2 / 8))
    assert not test.few
    # half of the mean drop of order 1 is the limit
    assert not replace(test, first=spread + 2 * test.chance + 1e-6).few
    assert replace(test, first=spread + 2 * test.chance - 1e-6).few


# ------------------------------ other areas ----------------------------
def test_areas_are_round_and_six_in_each_power_of_ten():
    assert list(constant_drop.areas(4500, 200000)) == [
        5000, 7000, 10000, 15000, 20000, 30000, 50000, 70000, 100000, 150000,
        200000]
    assert list(constant_drop.areas(5, 30)) == [5, 7, 10, 15, 20, 30]
    assert list(constant_drop.areas(7, 10)) == [7, 10]
    assert list(constant_drop.areas(40500, 40600)) == []


@pytest.mark.parametrize("passes, begins", [
    ("", 0), ("+++", 0), ("---", 3), ("--++", 2),
    ("-+-++", 3),               # one of the two in the middle is wrong
    ("--+-+++", 4), ("--+--++", 5),
    ("-+-", 3), ("+-", 2),      # as good behind the last one: there
    ("+-+", 2), ("++-+", 0), ("+--+++", 3)])
def test_the_place_that_parts_them_best(passes, begins):
    assert divide([mark == "+" for mark in passes]) == begins


def test_what_is_suggested():
    def made(passes):
        others = tuple(
            DropTest(1000.0 * i, np.arange(5.0), np.arange(5.0) + 9 * (
                mark == "-")) for i, mark in enumerate(passes, start=1))
        assert "".join("-+"[test.passes] for test in others) == passes
        return Drops(others[0], others, divide([
            test.passes for test in others]))
    drops = made("-+--++-+++")
    assert drops.least == 5000
    assert [[test.area for test in tests] for tests in drops.odd] == [
        [2000], [7000]]
    assert made("----").least is None and made("++++").least is None
    assert made("---+-").least is None  # as good as none at all


# -------------------------------- a case --------------------------------
@pytest.fixture(scope="module")
def case(built):  # noqa: F811
    return read_case(built / CASE)


def changed(case, **fields):
    return replace(case, fields={**case.fields, **{
        name: replace(case.fields[name], values=values)
        for name, values in fields.items()}})


def test_camp_branch_has_few_streams(case):
    drops = constant_drop.of_case(case)
    own = drops.own
    assert own.area == 47571.5 and own.streams == (20, 8)
    assert own.means == pytest.approx((76.72, 113.12), abs=0.005)
    assert own.t == pytest.approx(-1.405, abs=0.001)
    assert own.passes and own.enough and own.few
    assert own.chance == pytest.approx(51.8, abs=0.05)
    # five cells have 3964 m2; above 0.05 km2 fewer than five are left
    assert [test.area for test in drops.others] == [
        5000, 7000, 10000, 15000, 20000, 30000, 50000]
    assert [test.passes for test in drops.others] == [
        False, False, True, True, False, True, True]
    assert drops.known and drops.least == 10000
    assert [[test.area for test in tests] for tests in drops.odd] == [
        [], [20000]]


def arrays(case):
    """Of each cell: the one that it drains to, how many cells drain through
    it, and its height with the pits filled."""
    inside = case.fields["basin_mask"].values == 1
    return (constant_drop.downstream(case.fields["flow_direction"].values,
                                     inside),
            np.rint(np.where(inside, case.fields["drainage_area"].values, 0)
                    / (case.grid.dx * case.grid.dy)).ravel(),
            case.fields["elevation_routing"].values.astype(float).ravel())


@pytest.mark.parametrize("cell, area, least", [
    (225.0, 1500, 7),           # 1,000 m2 are more than four cells and less
    (190.0, 1000, 6),           # than five, and more than five
    (100.0, 500, 5)])           # just five
def test_the_smallest_area_that_is_tried(case, cell, area, least):
    """If the cells of this case had so many m2."""
    to, cells, height = arrays(case)
    first = next(constant_drop.of_areas(to, cell * cells, height, cell))
    assert first.area == area
    known = constant_drop.drop_test(to, cells, height, cells >= least, least)
    assert first.streams == known.streams and first.means == known.means


def test_the_numbers_are_those_of_taudem(case):
    """TauDEM 5.3.8 on the directions and the filled elevation of this case,
    for 60 areas from 5 to 300 cells. See the README of the fixture."""
    to, cells, height = arrays(case)
    with open(TAUDEM) as lines:
        rows = [[float(number) for number in row]
                for row in list(csv.reader(lines))[1:-1]]
    assert len(rows) == 60 and rows[0][0] == 5
    for area, _, ones, others, mean, mean_of_others, *_, t in rows:
        test = constant_drop.drop_test(to, cells, height, cells >= area,
                                       area)
        assert test.streams == (ones, others)
        assert test.means == pytest.approx((mean, mean_of_others), abs=1e-3)
        assert test.t == pytest.approx(t, abs=1e-5)


def test_the_surface_that_the_directions_follow_counts(case):
    """The filled one, where the case has it, and else the one of the
    source."""
    known = constant_drop.of_case(case).own
    higher = changed(case, elevation=case.fields["elevation"].values * 2)
    assert constant_drop.of_case(higher).own.means == known.means
    fields = {name: item for name, item in higher.fields.items()
              if name != "elevation_routing"}
    twice = constant_drop.of_case(replace(higher, fields=fields)).own
    assert twice.means == pytest.approx([2 * mean for mean in known.means],
                                        rel=0.01)
    assert twice.streams == known.streams


def test_channels_that_are_not_those_of_the_area(case):
    """As GRASS draws them. The test of the case's own channels stands, and
    nothing is said of other areas."""
    network = case.network
    cells = network.channel_cells
    fewer = cells[cells.sequence > 0]
    other = replace(case, network=replace(network, channel_cells=fewer))
    drops = constant_drop.of_case(other)
    assert not drops.known and not drops.others and drops.least is None
    assert drops.own.streams != constant_drop.of_case(case).own.streams


def test_a_channel_begins_where_just_the_area_drains(case):
    """As on Chiwawa, where 50 cells of 90 m are the 0.405 km2 of PNNL."""
    cells = case.network.channel_cells
    least = case.fields["drainage_area"].values[cells.row, cells.col].min()
    known = case.parameters["routing.channel_area_m2"]
    assert constant_drop.of_case(replace(case, parameters={
        **case.parameters, "routing.channel_area_m2": replace(
            known, value=float(least))})).known


def test_the_area_is_the_one_that_the_case_was_made_with(case):
    known = case.parameters["routing.channel_area_m2"]
    other = replace(case, parameters={
        **case.parameters,
        "routing.channel_area_m2": replace(known, value=30000)})
    drops = constant_drop.of_case(other)
    assert drops.own.area == 30000 and not drops.known
