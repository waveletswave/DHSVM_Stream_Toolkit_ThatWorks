"""The criteria of T18 (scripts/acceptance/t18_end_to_end.py). The tables that
were recorded meet them, and a number that breaks one is named. DHSVM is not
run here."""

import importlib
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
RECORD = ROOT / "docs" / "audit" / "end_to_end_2026_12_28"
PLACES = "CB_MET", "CB_DHSVM", "CB_GDAL_PYTHON", "CB_WORK", "CHI_WORK"


@pytest.fixture(scope="module")
def t18():
    """The script. It asks for files and folders that only a run needs."""
    with pytest.MonkeyPatch.context() as patch:
        for name in PLACES:
            patch.setenv(name, "/not/there")
        patch.syspath_prepend(ROOT / "scripts" / "diagnostics" / "chiwawa_ef5")
        patch.syspath_prepend(ROOT / "scripts" / "acceptance")
        yield importlib.import_module("t18_end_to_end")


@pytest.fixture
def failures(t18):
    """What the criteria say of the recorded tables after a change in a row:
    change(table, wanted, **new) changes the one row that has these values."""
    tables = {name: [
        {"limit_pct": "", **{key: value for key, value in row.items()
                             if pd.notna(value)}}
        for row in pd.read_csv(RECORD / f"{name}.csv").to_dict("records")]
        for name in ("second_build", "runs", "flow_change")}

    def change(table=None, wanted=None, drop=False, **new):
        if table:
            row, = [row for row in tables[table]
                    if all(row[key] == wanted[key] for key in wanted)]
            if drop:
                tables[table].remove(row)
            row |= new
        return t18.failures(tables, [], (t18.Chiwawa, t18.CampBranch,
                                         t18.Arrowwood))
    return change


def test_the_recorded_tables_meet_the_criteria(failures):
    assert failures() == []


def run(basin, name, number="second"):
    return {"basin": basin, "run": name, "pass": number}


# a run of this package that has a limit; the case that it is compared with;
# runs that have none
LIMITED = run("arrowwood", "grass_values")
COMPARED = run("arrowwood", "present")
OTHERS = run("chiwawa", "present"), run("camp_branch", "pyflwdir_tables")


@pytest.mark.parametrize("which, error", [
    (LIMITED, 0.2), (LIMITED, -0.2), (COMPARED, 0.202), (COMPARED, -1),
    *((which, 1) for which in OTHERS)])
def test_a_mass_error_up_to_the_limit_is_none(failures, which, error):
    assert failures("runs", which, mass_error_mm=error) == []


@pytest.mark.parametrize("which, error", [
    (LIMITED, 0.201), (LIMITED, -0.201), (COMPARED, 1.001), (COMPARED, 50),
    (COMPARED, np.nan), *((which, -1.001) for which in OTHERS)])
def test_a_larger_mass_error_is_named(failures, which, error):
    assert failures("runs", which, mass_error_mm=error) == [
        f"{which['basin']}, {which['run']}, second pass: the mass error is "
        f"{error} mm"]


@pytest.mark.parametrize("new", [
    {"files_with_nan": 1}, {"from_the_first_to_the_last": "no"}])
def test_a_run_that_did_not_end_well_is_named(failures, new):
    said, = failures("runs", COMPARED, **new)
    assert said.startswith("arrowwood, present, second pass: ")


@pytest.mark.parametrize("new", [{"not_the_same": 1}, {"files": 0}])
def test_a_second_build_that_differs_is_named(failures, new):
    said, = failures("second_build", {"run": "grass_end"}, **new)
    assert said.startswith("chiwawa, grass_end: ")


FLOW = {**LIMITED, "against": "present", "point": "1.65 km2"}


@pytest.mark.parametrize("key", ["all_pct", "nov_mar_pct", "2016_pct"])
@pytest.mark.parametrize("value", [5.01, -5.01, np.nan])
def test_a_flow_beyond_its_limit_is_named(failures, key, value):
    assert failures("flow_change", FLOW, **{key: value}) == [
        f"arrowwood, grass_values, 1.65 km2: {key} is {value}, the limit 5.0"]


def test_only_the_flow_that_has_a_limit_is_held_to_it(failures):
    assert failures("flow_change", {**FLOW, "against": "deep_cut"},
                    all_pct=99) == []
    assert failures("flow_change", FLOW, all_pct=5, nov_mar_pct=-5,
                    nse_daily=-9) == []


def test_every_place_has_its_row(failures):
    assert failures("flow_change", FLOW, drop=True) == [
        "23 places have a limit"]


def test_what_wader_says_besides_is_named(t18):
    assert t18.failures({"second_build": [], "runs": [], "flow_change": []},
                        ["what wader says"], ()) == ["what wader says"]


# --------------------------- every reach -------------------------------
def test_the_channels_of_a_cell_divide_its_water_by_their_length(t18):
    """Water flows to the east, on a plane, into the last cell. There the
    reaches 1 and 2 end and 3 begins."""
    dem = np.tile(np.arange(5.0, 0, -1), (3, 1))
    mask = np.zeros(dem.shape, bool)
    mask[1] = True
    channels = [(9, 1, 10.0), (9, 2, 30.0), (9, 3, 60.0)]
    land = t18.land_of(dem, mask, 30.0, channels, {1: 3, 2: 3, 3: 0})
    for reach, share in {1: 0.1, 2: 0.3, 3: 1}.items():
        assert land(reach) == pytest.approx(share * mask)
    above = t18.cells_above(
        dem, mask, 30.0, {reach: [(1, 4)] for reach in (1, 2, 3)},
        {1: 3, 2: 3, 3: 0}, {"end": 3, "above": 1})
    assert above["end"].sum() == 5 and not above["above"].any()


def test_water_that_reaches_no_channel_is_the_land_of_none(t18):
    """The channel is in the third of five cells, and the last two lie below
    it."""
    dem = np.tile(np.arange(5.0, 0, -1), (3, 1))
    mask = np.zeros(dem.shape, bool)
    mask[1] = True
    land = t18.land_of(dem, mask, 30.0, [(7, 1, 30.0)], {1: 0})
    assert land(1).tolist() == [[0] * 5, [1, 1, 1, 0, 0], [0] * 5]


@pytest.mark.parametrize("other, by, expected", [
    ([[1, 1, 1, 1]], (0, 0), 100), ([[1, 0, 0, 0]], (0, 0), 25),
    ([[0, 0, 0, 0]], (0, 0), 0),
    # of a cell that both have in part, the smaller part
    ([[1, 1, 1, 0.5]], (0, 0), 87.5),
    # a grid that begins two columns further to the east, and one that begins
    # two further to the west; what lies outside is land of the other only
    ([[1, 1, 1, 1]], (0, 2), 50), ([[1, 1, 1, 1]], (0, -2), 50),
    ([[1, 1, 1, 1]], (1, 0), 0), ([[1, 1, 1, 1]], (-1, 0), 0),
    ([[1] * 8], (0, 0), 50), ([[0] * 4, [1] * 4], (-1, 0), 100)])
def test_the_land_that_two_reaches_both_have(t18, other, by, expected):
    assert t18.same_land(np.ones((1, 4)), np.array(other), by) == expected


def line(*cols, row=0):
    return np.array([(row, col) for col in cols])


@pytest.mark.parametrize("cells, expected", [
    # that with the most of the four cells within one cell of its own
    ({1: line(0, 1), 2: line(1, 2, 3)}, (2, 4, True)),
    # of two such the one that is more often in the same place
    ({1: line(0, 1, 2, 3, row=1), 2: line(0, 1, 2, 3)}, (2, 4, True)),
    # half of the four is enough, less is not
    ({1: line(3, 4, 5)}, (1, 2, True)), ({1: line(4, 5)}, (1, 1, False)),
    # a long one that only passes by is another reach
    ({1: line(*range(20))}, (1, 4, False))])
def test_the_reach_that_runs_along_another(t18, cells, expected):
    assert t18.along(line(0, 1, 2, 3), cells) == expected
