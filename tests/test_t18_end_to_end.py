"""The criteria of T18 (scripts/acceptance/t18_end_to_end.py). The tables that
were recorded meet them, and a number that breaks one is named. DHSVM is not
run here."""

import importlib
import re
from datetime import datetime
from pathlib import Path
from types import SimpleNamespace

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


@pytest.mark.parametrize("cells, expected", [
    # a small branch, which ends where it meets the larger one
    ("a", [1]),
    # no land, or land whose water comes to no reach
    ("", []), ("e", []),
    # the larger one of the two goes on in 3, up to the stream of 4. With the
    # land between, 3 has more of it than 2, but 2 has less besides
    ("b", [2, 3]), ("bc", [2, 3]), ("abc", [3, 2]),
    # above 3 the stream is where the most of the land is, although the
    # whole land of 2 is larger than that of 1
    ("aBc", [3, 1]),
    ("d", [4, 5]), ("abcdf", [5, 4])])
def test_the_stream_that_has_a_land(t18, cells, expected):
    """1 and 2 meet above 3, and 3 and 4 above 5. A capital letter stands for
    one cell of those that have it."""
    own = np.array(list("aabbbcddddddddfe"))
    above = {1: "a", 2: "b", 3: "abc", 4: "d", 5: "abcdf"}
    land = t18.Land(np.arange(own.size)[None], {
        reach: np.isin(own, list(letters)).astype(float)
        for reach, letters in above.items()}, {1: 3, 2: 3, 3: 5, 4: 5, 5: 0})
    wanted = np.isin(own, list(cells)).astype(float)
    for letter in filter(str.isupper, cells):
        wanted[np.flatnonzero(own == letter.lower())[0]] = 1
    assert land.stream(wanted[None]) == expected


@pytest.fixture
def small(t18, monkeypatch, tmp_path):
    """A basin of three slopes that fall to the east, into the channel at
    their foot: a small one with reach 1, a larger one next to it with 2 and
    one further south with 4. All go on in 3. A slope in the north has a
    reach of its own, 5, and lies outside the new basin. The new network has
    a reach on the second slope and the one at the foot. Its grid begins one
    row and one column before that of the present case."""
    mask = np.zeros((5, 7), bool)
    mask[1, 3:6] = mask[2, :6] = mask[4, 3:6] = mask[1:, 6] = True
    inside = mask.copy()
    mask[0, 3:6] = True
    dem = np.tile(np.arange(7.0, 0, -1), (5, 1))
    cells = {1: [(1, 4), (1, 5)], 2: [(2, 4), (2, 5)],
             3: [(1, 6), (2, 6), (3, 6), (4, 6)],
             4: [(4, 3), (4, 4), (4, 5)], 5: [(0, 4), (0, 5)]}
    streams = tmp_path / "streams"
    streams.mkdir()
    (streams / "stream.map.dat").write_text("".join(
        f"{col} {row} {reach} 30.0 0.1 1.0\n"
        for reach, own in cells.items() for row, col in own))
    (streams / "stream.network.dat").write_text("".join(
        f"{reach} 1 0.1 60.0 1 {to}\n"
        for reach, to in {1: 3, 2: 3, 4: 3, 3: 0, 5: 0}.items()))
    basin = SimpleNamespace(
        name="small", mask=mask.astype(int), dem=dem, streams=streams,
        grid=SimpleNamespace(dx=30.0, north=150.0, west=0.0),
        start=datetime(2016, 10, 1), years=("2016", "2017"),
        at_every_reach=("present", "other"))
    new = [(2, 4, 1), (2, 5, 1), *((row, 6, 2) for row in (1, 2, 3, 4))]
    monkeypatch.setattr(t18, "read_case", lambda folder: SimpleNamespace(
        fields={name: pd.DataFrame(np.pad(field, ((1, 0), (1, 0)), "edge"
                                          if name == "elevation" else
                                          "constant"))
                for name, field in (("elevation", dem),
                                    ("basin_mask", inside.astype(int)))},
        grid=SimpleNamespace(dx=30.0, dy=30.0, north=180.0, west=-30.0,
                             shape=(6, 8)),
        network=SimpleNamespace(
            channel_cells=pd.DataFrame(
                [(row + 1, col + 1, reach, 30.0) for row, col, reach in new],
                columns=["row", "col", "reach_id", "length"]),
            reaches=pd.DataFrame({"reach_id": [1, 2],
                                  "downstream_id": [2, 0]}),
            outlets=pd.DataFrame({"reach_id": [2]}))))

    def folder(name, **flows):
        """A run with these flows on the first of six months; the first
        lies in the days that are left out."""
        (tmp_path / name / "output").mkdir(parents=True)
        (tmp_path / name / "output" / "Streamflow.Only").write_text(
            "Date " + " ".join(f'"{key}"' for key in flows) + "\n" + "".join(
                f"{month:02}.01.{year}-00:00:00 "
                + " ".join(str(flow[i]) for flow in flows.values()) + "\n"
                for i, (month, year) in enumerate((
                    (10, 2016), (11, 2016), (12, 2016), (1, 2017), (5, 2017),
                    (9, 2017)))))
        return tmp_path / name
    names = "r1", "r2", "r3", "r4", "r5"
    old = folder("present", **dict.fromkeys(names, (99, 1, 1, 1, 1, 1)))
    other = folder("other", **dict.fromkeys(names, (99, 2, 2, 2, 2, 2)))
    made = {"first": folder("first", reach_1=(7,) * 6, outlet_1=(7,) * 6),
            "second": folder("second", reach_1=(5, 1, 1, 1, 1, 2),
                             outlet_1=(5, 2, 2, 2, 1, 1))}
    return basin, {("present", "second"): old, ("other", "second"): other,
                   **{(f"{engine}_values", number): found
                      for engine in t18.ENGINES
                      for number, found in made.items()}}


def test_every_reach_has_a_row(t18, small):
    basin, folders = small
    rows = pd.DataFrame(t18.reach_rows(basin, folders))
    assert rows.engine.tolist() == ["pyflwdir"] * 5 + ["grass"] * 5
    half = [part.drop(columns="engine").reset_index(drop=True)
            for _, part in rows.groupby("engine")]
    pd.testing.assert_frame_equal(*half)
    rows = half[0].set_index("reach")
    assert rows.cells.to_dict() == {1: 2, 2: 2, 3: 4, 4: 3, 5: 2}
    # 3, 6, 16, 3 and 3 cells of 900 m2
    assert rows.km2.tolist() == [0.003, 0.005, 0.014, 0.003, 0.003]
    # 1 lies beside the new reach of 2, and 4 and 5 have none along them
    assert rows.new_reach.to_dict() == {1: 1, 2: 1, 3: 2, 4: "", 5: ""}
    assert rows.another_stream.dropna().to_dict() == {1: 2, 2: "", 3: ""}
    assert rows.same_land_pct.dropna().to_dict() == {1: 0, 2: 100, 3: 100}
    assert rows.area_pct.dropna().to_dict() == {1: 100, 2: 0, 3: 0}
    # by the land 1 and 4 are nearest to the reach at the foot of the slopes,
    # and 5 to none
    assert rows.new_reach_by_land.to_dict() == {1: 2, 2: 1, 3: 2, 4: 2, 5: ""}
    assert rows.by_land_pct.to_dict() == {
        1: 18.75, 2: 100, 3: 100, 4: 18.75, 5: ""}


def test_the_flow_of_a_reach_is_that_of_the_period_and_its_parts(t18, small):
    """Of the second pass, without the first five days."""
    basin, folders = small
    rows = pd.DataFrame(t18.reach_rows(basin, folders)[:5]).set_index("reach")
    flows = [key for key in rows if re.fullmatch(
        r"(other_)?(all|nov_mar|\d{4})_pct", key)]
    assert flows == ["all_pct", "nov_mar_pct", "2016_pct", "2017_pct",
                     "other_all_pct", "other_nov_mar_pct"]
    assert rows.loc[2, flows].tolist() == [20, 0, 0, 33.33, -40, -50]
    assert rows.loc[3, flows].tolist() == [60, 100, 100, 33.33, -20, 0]
    assert rows.loc[[4, 5], flows].isna().all(axis=None)


@pytest.fixture(scope="module")
def reaches():
    """The recorded table of every reach. What a row lacks is empty in the
    file, and "" in the two columns in which the script says so."""
    return pd.read_csv(RECORD / "reaches.csv").fillna(
        {"new_reach": "", "another_stream": ""})


def test_the_short_table_is_made_of_that_of_every_reach(t18, reaches):
    rows = []
    for basin in (t18.Chiwawa, t18.CampBranch, t18.Arrowwood):
        rows += t18.short_rows(basin, reaches[reaches.basin == basin.name])
    assert pd.DataFrame(rows).to_csv(index=False, lineterminator="\n") == (
        RECORD / "reaches_in_short.csv").read_text()


def test_the_tables_of_the_deeper_cut_agree(t18, reaches):
    """Those of t18_deep_cut.py. What it says of a reach against `no_old_snow`
    stands in the table of every reach too, and its short table is made of its
    reaches."""
    script = importlib.import_module("t18_deep_cut")
    own = pd.read_csv(RECORD / "deep_cut_reaches.csv")
    assert pd.DataFrame(script.compared(own)).to_csv(
        index=False, lineterminator="\n") == (
            RECORD / "deep_cut.csv").read_text()
    paired = reaches[(reaches.basin == "chiwawa") & (reaches.new_reach != "")]
    both = [name for name in own if name in reaches]
    assert both == ["engine", "reach", "km2", "new_reach", "area_pct",
                    "no_old_snow_all_pct", "no_old_snow_nov_mar_pct"]
    assert own[both].values.tolist() == paired[both].values.tolist()
