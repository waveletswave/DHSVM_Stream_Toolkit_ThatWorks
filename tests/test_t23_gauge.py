"""The comparison of T23 (scripts/acceptance/t23_*.py), on made-up days. Both
programs make the same tables from them, and a mistake that is made on purpose
is named. No model is run here, and nothing is fetched."""

import gzip
import importlib
import json
import shutil
from datetime import date, datetime, timedelta
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from casewright.report import flow as page

ROOT = Path(__file__).resolve().parents[1]
PLACES = ("CB_MET", "CB_DHSVM", "CB_GDAL_PYTHON", "CB_WORK", "CHI_WORK",
          "T23_WORK")


def script(name):
    """A script. Some ask for files and folders that only a run needs."""
    with pytest.MonkeyPatch.context() as patch:
        for place in PLACES:
            patch.setenv(place, "/not/there")
        patch.syspath_prepend(ROOT / "scripts" / "diagnostics" / "chiwawa_ef5")
        patch.syspath_prepend(ROOT / "scripts" / "acceptance")
        return importlib.import_module(name)


@pytest.fixture(scope="module")
def t23():
    return script("t23_gauge")


@pytest.fixture(scope="module")
def again():
    return script("t23_again")


@pytest.fixture(scope="module")
def runs():
    return script("t23_runs")


# ----------------------------- made-up days ----------------------------
def written(table, path, decimals):
    table.round(decimals).to_csv(path, index_label="day",
                                 date_format="%Y-%m-%d")


@pytest.fixture(scope="module")
def right(t23, tmp_path_factory):
    """A folder with days that nobody measured, and the tables of them."""
    folder, random = tmp_path_factory.mktemp("days"), np.random.default_rng(23)
    days = t23.period(*t23.ALL)
    since = (days - pd.to_datetime([
        f"{year - 1}-10-01" for year in t23.water_year(days)])).days
    many = len(days)

    def noise(size):
        return np.exp(random.normal(0, size, many))
    feet = noise(0.3) * (150 + 1800 * np.exp(-((since - 240) / 30) ** 2))
    written(pd.DataFrame({
        "flow_ft3s": np.round(feet),
        "estimated": np.where(random.random(many) < 0.1, "yes", "")}, days),
        folder / "gauge_days.csv", 0)
    for name, years in t23.RUNS.items():
        written(pd.DataFrame({
            "flow_m3s": 0.02 * np.roll(feet, 3) * noise(0.05),
            "precipitation_mm": random.gamma(0.3, 10, many),
            "evapotranspiration_mm": random.random(many),
            "snow_mm": 100 * random.random(many),
            "storage_change_mm": random.normal(0, 1, many)}, days)[
                f"{years[0] - 1}-10-01":f"{years[1]}-09-30"],
            folder / f"days_{name}.csv", 3)
    flow = pd.read_csv(folder / "days_C.csv", index_col="day",
                       parse_dates=True)[["flow_m3s"]]
    written(flow * 1.0002, folder / "days_C_in_rows.csv", 5)
    flow = pd.read_csv(folder / "days_A.csv", index_col="day",
                       parse_dates=True)[["flow_m3s"]]
    written(pd.concat([1.004 * flow["2003-10-01":"2004-09-30"],
                       1.01 * flow["2008-10-01":"2009-09-30"]]),
            folder / "days_A_goes_on.csv", 5)
    months = pd.date_range("1991-10-01", "2013-09-01", freq="MS")
    weather = pd.DataFrame(random.gamma(2, 50, (len(months), 7)), months, [
        "aorc_basin_mm", *(f"{key}_{name}_mm" for key in ("aorc", "pnnl")
                           for name in t23.STATIONS)])
    written(weather, folder / "weather_months.csv", 2)
    stations = pd.DataFrame(random.gamma(0.3, 0.4, (many, 3)), days,
                            [f"{name}_precipitation_in"
                             for name in t23.STATIONS])
    snow = np.maximum(0, 1 - np.abs(since.to_numpy() - 150) / 110)
    stations["trinity_snow_in"] = 40 * snow
    of_trinity = [name for name in stations if name.startswith("trinity")]
    stations.loc[:"2010-08-17", of_trinity] = np.nan
    stations.loc["1997-03-03":"1997-03-05",
                 "pope_ridge_precipitation_in"] = np.nan
    written(stations, folder / "station_days.csv", 1)
    written(pd.DataFrame({f"{name}_snow_mm": top * snow for name, top in (
        ("A", 500), ("C", 900), ("D", 950))}, days)["2010-10-01":],
        folder / "trinity_days.csv", 1)
    t23.write(t23.tables_of(t23.Days(folder)), folder)
    return folder


@pytest.fixture
def folder(right, tmp_path):
    """A copy that a test may spoil."""
    return shutil.copytree(right, tmp_path / "days")


def table(folder, name, **wanted):
    """The row of a table that has these values."""
    found = pd.read_csv(folder / f"{name}.csv", dtype=str)
    for column, value in wanted.items():
        found = found[found[column] == value]
    row, = found.to_dict("records")
    return row


# ----------------------------- the two programs ------------------------
def test_the_second_program_makes_the_same_tables(again, right):
    wrong, compared = again.problems(right)
    assert wrong == []
    assert compared > 4000


@pytest.mark.parametrize("name, value, told", [
    # ft3 read as m3
    ("FT3", 1.0, {"volume", "fit", "years", "low_high", "water"}),
    # inches read as mm
    ("INCH", 1.0, {"station_rain", "station_snow"}),
    # the area of the gauge taken for that of the basin
    ("BASIN_KM2", 170 * 1.609344 ** 2, {
        "volume", "fit", "years", "low_high", "water", "shading",
        "rows_check", "rows_of_a"}),
    # November left out of the winter
    ("WINTER", (12, 1, 2, 3), {"volume", "shading", "station_rain"})])
def test_a_wrong_number_is_found_by_the_second_program(
        t23, again, folder, monkeypatch, name, value, told):
    monkeypatch.setattr(t23, name, value)
    t23.write(t23.tables_of(t23.Days(folder)), folder)
    wrong, _ = again.problems(folder)
    assert {line.split(",")[0] for line in wrong} == told


@pytest.mark.parametrize("which", ["gauge", "A"])
def test_a_flow_that_is_a_day_late_is_found(t23, again, folder, which):
    data = t23.Days(folder)
    if which == "gauge":
        data.gauge = data.gauge.shift(1).bfill()
    else:
        data.flows["A"] = data.flows["A"].shift(1).bfill()
    t23.write(t23.tables_of(data), folder)
    wrong, _ = again.problems(folder)
    assert {"fit", "years", "time"} <= {line.split(",")[0] for line in wrong}


def test_a_table_with_a_row_less_or_another_number_is_found(again, folder):
    path = folder / "volume.csv"
    first, *others = path.read_text().splitlines()
    lost = others.pop(20)
    others[3] = others[3].replace(others[3].split(",")[-2], "12.3")
    path.write_text("\n".join([first, *others]) + "\n")
    wrong, _ = again.problems(folder)
    assert [line for line in wrong if "is missing" in line] == [
        f"volume: the row {' '.join(lost.split(',')[:3])} is missing"]
    assert sum("difference_mm is 12.3, not" in line for line in wrong) == 1


def a_day_more(lines):
    day, comma, numbers = lines[-1].partition(",")
    day = date.fromisoformat(day) + timedelta(1)
    return [*lines, f"{day}{comma}{numbers}"]


@pytest.mark.parametrize("name", ["gauge_days", "days_A", "days_B",
                                  "station_days"])
@pytest.mark.parametrize("spoil, place, said", [
    (lambda lines: lines[:500] + lines[501:], 500, "is missing"),
    (lambda lines: lines[:501] + lines[500:], 500, "is there twice"),
    (lambda lines: lines[:-1], -1, "is missing"),
    (a_day_more, None, "does not belong there")])
def test_a_day_too_few_or_too_many_stops_both(t23, again, folder, name,
                                              spoil, place, said):
    path = folder / f"{name}.csv"
    lines = path.read_text().splitlines()
    new = spoil(lines)
    path.write_text("\n".join(new) + "\n")
    day = (new[-1] if place is None else lines[place]).split(",")[0]
    with pytest.raises(SystemExit, match=f"{name}.csv: {day} {said}"):
        t23.Days(folder)
    wrong, compared = again.problems(folder)
    assert compared == 0 and wrong[0].startswith(f"{name}.csv: ")


def test_a_day_without_a_number_stops_it(t23, folder):
    path = folder / "days_E.csv"
    lines = path.read_text().splitlines()
    lines[700] = lines[700].replace(lines[700].split(",")[1], "")
    path.write_text("\n".join(lines) + "\n")
    with pytest.raises(SystemExit, match="E: a day without a number"):
        t23.Days(folder)


# ----------------------------- the numbers by hand ---------------------
def test_a_cubic_foot_a_second_is_this_much_water(t23):
    # 28.316847 m3 in each of 86,400 s are 2,446,575.5 m3, on 440.298 km2
    assert t23.mm(1000 * t23.FT3, t23.GAUGE_KM2) == pytest.approx(
        5.55664, abs=1e-5)
    assert t23.GAUGE_KM2 == pytest.approx(440.298, abs=1e-3)
    assert t23.BASIN_KM2 == pytest.approx(445.954, abs=1e-3)


def series(*numbers, start="2000-10-01"):
    return pd.Series(numbers, pd.date_range(start, periods=len(numbers)),
                     dtype=float)


def test_the_measures_of_a_short_series(t23):
    gauge = series(1, 2, 3, 4)
    assert t23.nse(gauge, gauge) == 1
    assert t23.kge(gauge, gauge)[0] == pytest.approx(1)
    # 1 off in each day, and a variance of 5 in four days
    assert t23.nse(gauge + 1, gauge) == pytest.approx(1 - 4 / 5)
    # the mean of the gauge itself has an NSE of 0
    assert t23.nse(gauge * 0 + 2.5, gauge) == 0
    # twice the water: only the spread and the volume are off, both by 1
    whole, correlation, spread, share = t23.kge(2 * gauge, gauge)
    assert (correlation, spread, share) == pytest.approx((1, 2, 2))
    assert whole == pytest.approx(1 - np.sqrt(2))


def test_half_of_the_water_and_the_highest_days(t23):
    flow = series(1, 1, 6, 2)
    assert t23.half_day(flow) == pd.Timestamp("2000-10-03")
    assert t23.half_day(series(5, 1, 2, 2)) == pd.Timestamp("2000-10-01")
    # 200 days: two of them are the highest 1%
    assert t23.high(series(*range(1, 201))) == 200 + 199


@pytest.mark.parametrize("days", [-4, 0, 7])
def test_a_run_that_comes_late_is_told_by_its_days(t23, days):
    random = np.random.default_rng(5)
    gauge = series(*np.convolve(random.random(400), np.ones(5), "valid"))
    run = 0.5 * gauge.shift(days).bfill().ffill()
    assert t23.late_by(run, gauge)[0] == days


def test_the_calendar_leaves_out_the_year_itself(t23):
    days = t23.period(1992, 2013)
    flow = pd.Series(t23.water_year(days), days, dtype=float)
    found = t23.calendar(flow)
    others = [year for year in range(1992, 2014) if year != 1995]
    assert found["1995-05-01"] == pytest.approx(np.mean(others))
    # February 29 lies between its neighbours
    assert found["1996-02-29"] == pytest.approx(
        (found["1996-02-28"] + found["1996-03-01"]) / 2)


def test_the_parts_of_a_year(t23):
    flow = series(*[1.0] * 730, start="1998-10-01")     # no leap day
    found = t23.parts_of(flow[:"2000-02-28"], (1999, 2000))
    assert found["October"] == 31 and found["November"] == 30
    assert found["February"] == 28 and found["March"] == 31 / 2
    assert found["Nov-Mar"] == (151 + 120) / 2


def test_the_winter_and_the_months_add_up(right):
    parts = {part: float(table(right, "volume", run="A", years="1992-2013",
                               part=part)["gauge_mm"])
             for part in ("year", "Nov-Mar", "October", "November",
                          "December", "January", "February", "March", "April",
                          "May", "June", "July", "August", "September")}
    months = [mm for part, mm in parts.items() if part not in (
        "year", "Nov-Mar")]
    assert sum(months) == pytest.approx(parts["year"], abs=1)
    assert sum(months[1:6]) == pytest.approx(parts["Nov-Mar"], abs=0.5)


def test_what_terrain_shading_changes(t23, folder):
    days = pd.read_csv(folder / "days_E.csv", index_col="day")
    days["flow_m3s"] *= 0.9
    days["snow_mm"] *= 2
    days["evapotranspiration_mm"] += 0.5        # in each of 8,036 days
    days.to_csv(folder / "days_E_no_shading.csv")
    t23.write(t23.tables_of(t23.Days(folder)), folder)

    def row(part, run="E"):
        return table(folder, "shading", run=run, part=part)
    for part in ("year", "Nov-Mar", "May", "highest 1%", "1992", "2013"):
        assert row(part)["difference_pct"] == "-10.0"
    for part in ("snow at the end of May", "snow at the end of June",
                 "snow left 1992", "snow left 2013"):
        assert row(part)["difference_pct"] == "100.0"
    last = days["snow_mm"]["2013-09-30"]
    assert float(row("snow left 2013")["without_mm"]) == pytest.approx(
        last, abs=0.051)
    air = row("evaporates")
    assert float(air["without_mm"]) - float(air["with_mm"]) == pytest.approx(
        0.5 * 8036 / 22, abs=0.11)
    # the other two pairs have nothing to do with it, and one run without
    # shading stands beside both of them
    others = [row("year", name) for name in ("E_mended", "E_right_maps")]
    assert others[0]["without_mm"] == others[1]["without_mm"]
    assert "-10.0" not in [other["difference_pct"] for other in others]


def test_a_run_of_six_years_stands_beside_the_same_six_of_the_other(
        t23, folder):
    days = pd.read_csv(folder / "days_A.csv", index_col="day")
    days = days["1997-10-01":"2003-09-30"]
    (days / 0.8).to_csv(folder / "days_A_right_maps.csv")
    t23.write(t23.tables_of(t23.Days(folder)), folder)
    rows = pd.read_csv(folder / "shading.csv", dtype=str)
    rows = rows[rows["run"] == "A_right_maps"].set_index("part")
    assert [part for part in rows.index if part[-1].isdigit()] == [
        "snow left 1998", "snow left 2003", *map(str, range(1998, 2004))]
    assert len(rows) == 26 and set(rows["difference_pct"]) == {"-20.0"}


def test_there_is_no_percent_where_no_snow_is_left(t23, again, folder):
    days = pd.read_csv(folder / "days_A.csv", index_col="day")
    days.loc["2003-09-30", "snow_mm"] = 0
    days.to_csv(folder / "days_A.csv")
    days["1997-10-01":"2003-09-30"].to_csv(folder / "days_A_right_maps.csv")
    t23.write(t23.tables_of(t23.Days(folder)), folder)
    path, row = folder / "shading.csv", "A_right_maps,snow left 2003,0.0,0.0,"
    assert f"{row}nan" in path.read_text().splitlines()
    assert again.problems(folder)[0] == []
    path.write_text(path.read_text().replace(f"{row}nan", f"{row}0.0"))
    assert again.problems(folder)[0] == [
        "shading, A_right_maps snow left 2003: difference_pct is 0.0, not nan"]


def test_a_year_has_the_three_parts_of_its_kge(right):
    for row in pd.read_csv(right / "years.csv").to_dict("records"):
        for days in ("", "measured_"):
            parts = [row[f"{days}{part}"]
                     for part in ("correlation", "spread", "volume")]
            assert row[f"{days}kge"] == pytest.approx(1 - np.sqrt(sum(
                (part - 1) ** 2 for part in parts)), abs=0.002)
        assert row["volume"] == pytest.approx(
            1 + row["difference_pct"] / 100, abs=0.0011)


# ----------------------------- the criteria ----------------------------
def test_rows_that_change_a_year_too_much_are_named(t23):
    tables = {"rain_check": [{"run": "A", "water_year": 1999,
                              "changed_pct": -0.099}],
              "rows_check": [{"water_year": 1999, "changed_pct": 0.1}]}
    assert t23.failures(tables) == []
    tables["rows_check"][0]["changed_pct"] = -0.11
    tables["rain_check"][0]["changed_pct"] = float("nan")
    assert [line.split(":")[0] for line in t23.failures(tables)] == [
        "rain_check", "rows_check"]


def test_what_is_held_against_a_tenth_of_a_percent_is_written_finer(t23):
    assert t23.printed("changed_pct", 0.0526) == "0.053"
    assert t23.printed("difference_pct", 0.0526) == "0.1"
    assert t23.printed("run_low_day_mm", 0.0526) == "0.053"
    assert t23.printed("run_mm", 0.0526) == "0.1"


# ----------------------------- what is sent ----------------------------
def sent(*days, **other):
    """What the USGS sends for some days."""
    return json.dumps({"features": [{"properties": {
        "monitoring_location_id": "USGS-12456500", "parameter_code": "00060",
        "statistic_id": "00003", "unit_of_measure": "ft^3/s",
        "approval_status": "Approved", "qualifier": None, "time": day,
        "value": str(100 + i), **other}} for i, day in enumerate(days)]})


THREE = pd.date_range("1995-11-29", "1995-12-01")
DAYS = "1995-12-01", "1995-11-29", "1995-11-30"     # in no order


def test_the_days_of_the_gauge_are_put_in_order(t23):
    found = t23.gauge_table(sent(*DAYS), THREE)
    assert list(found["flow_ft3s"]) == ["101", "102", "100"]
    assert set(found["estimated"]) == {""}
    found = t23.gauge_table(sent(*DAYS, qualifier=["ESTIMATED"]), THREE)
    assert set(found["estimated"]) == {"yes"}


@pytest.mark.parametrize("answer, said", [
    (sent(*DAYS[:2]), "1995-11-30 is missing"),
    (sent(*DAYS, DAYS[1]), "1995-11-29 is there twice"),
    (sent(*DAYS, "1995-12-02"), "1995-12-02 does not belong there"),
    (sent(*DAYS, unit_of_measure="m^3/s"), "unit_of_measure is"),
    (sent(*DAYS, statistic_id="00001"), "statistic_id is"),
    (sent(*DAYS, approval_status="Provisional"), "approval_status is"),
    (sent(*DAYS, qualifier=["ICE"]), "qualifiers")])
def test_another_answer_of_the_gauge_is_refused(t23, answer, said):
    with pytest.raises(SystemExit, match=said):
        t23.gauge_table(answer, THREE)


# 20.5 and 20.9 inches of snow, 0.3 of precipitation, in tenths of mm
STATION = """ID,DATE,ELEMENT,DATA_VALUE,M_FLAG,Q_FLAG,S_FLAG,OBS_TIME
USS0020A46S,20110101,PRCP,76,,I,T,
USS0020A46S,20110101,TMAX,-10,,,T,
USS0020A46S,20110102,WESD,5308,,,T,
USS0020A46S,20110101,WESD,5207,,,T,
"""


def test_the_days_of_a_station(t23):
    found, doubted = t23.station_table(STATION, "trinity")
    days = list(pd.date_range("2011-01-01", "2011-01-02"))
    assert list(found["trinity_snow_in"][days]) == [20.5, 20.9]
    rain = found["trinity_precipitation_in"][days]
    assert rain.iloc[0] == 0.3 and np.isnan(rain.iloc[1])
    assert doubted == [{"station": "trinity", "day": days[0], "inches": 0.3,
                        "what": "precipitation", "flag": "I"}]


@pytest.mark.parametrize("old, new, said", [
    ("PRCP,76,,I,T", "PRCP,76,,I,N", "PRCP is not from SNOTEL alone"),
    ("PRCP,76", "PRCP,79", "PRCP is not in tenths of an inch"),
    # mm where tenths of mm belong
    ("WESD,5308", "WESD,531", "WESD is not in tenths of an inch")])
def test_other_days_of_a_station_are_refused(t23, old, new, said):
    with pytest.raises(SystemExit, match=said):
        t23.station_table(STATION.replace(old, new), "trinity")


def test_a_year_with_a_gap_is_left_out_and_named(right):
    assert table(right, "station_gaps", station="pope_ridge") == {
        "station": "pope_ridge", "water_year": "1997", "missing_days": "3"}
    assert table(right, "station_rain", station="pope_ridge", part="year",
                 water_year="mean")["number"] == "21"
    assert table(right, "station_rain", station="trinity", part="Nov-Mar",
                 water_year="mean")["number"] == "3"


def test_the_snow_of_a_run_and_of_the_station_belong_to_the_same_day(right):
    """Both have the same made-up snow, each at the end of the day."""
    days = {name: table(right, "station_snow", water_year="2012", series=name)
            for name in ("measured", "C")}
    for column in ("largest_day", "gone_day"):
        assert days["C"][column] == days["measured"][column]


def test_snow_that_never_goes_stops_the_tables(t23, folder):
    path = folder / "trinity_days.csv"
    days = pd.read_csv(path, index_col="day")
    days["D_snow_mm"] += 1
    days.to_csv(path)
    with pytest.raises(SystemExit, match="D: the snow of 2011 does not go"):
        t23.tables_of(t23.Days(folder))


# ----------------------------- the runs --------------------------------
def test_every_run_has_each_of_its_years_once(t23, runs):
    short = {f"C_{what}": (1992, 1992) for what in runs.SINGLE}
    wanted = {**t23.RUNS, "C_in_rows": t23.ALL, **short}
    assert set(runs.RUNS) == {*wanted, "A_goes_on"}
    for name, run in runs.RUNS.items():
        if run.after:
            continue
        first, last = wanted[name]
        years = [year for row in run.rows
                 for year in range(row[0], row[1] + 1)]
        assert years == list(range(first, last + 1))
        for row in run.rows:
            parts = runs.pieces(run, row)
            # one year to warm up, and nothing between two pieces
            assert parts[0][0] == row[0] - 1 and parts[-1][1] == row[1]
            for one, two in zip(parts, parts[1:]):
                assert two[0] == one[1] + 1
            assert (len(parts) > 1) == run.by_year


def test_a_row_that_goes_on_starts_where_the_one_before_ended(
        t23, runs, tmp_path, monkeypatch):
    monkeypatch.setattr(runs, "WORK", tmp_path)
    run = runs.RUNS["A_goes_on"]
    assert run[:3] == runs.RUNS["A"][:3]
    assert run.rows == tuple((year, year) for year in t23.GOES_ON)
    # both begin a row of A, so A comes to them from a cold start
    assert {first for first, _ in run.rows} <= {
        first for first, _ in runs.RUNS["A"].rows}
    for row, before in ((2004, 2004), (1998, 2003)), ((2009, 2009),
                                                      (2004, 2008)):
        assert runs.pieces(run, row) == [row]       # no year to warm up
        with pytest.raises(SystemExit, match="A has not come to its end"):
            runs.beginning("A_goes_on", row)
        kept = runs.folder_of("kept", "A", before, (before[1],) * 2)
        kept.mkdir(parents=True)
        (kept / "done.json").write_text("{}")
        assert runs.beginning("A_goes_on", row) == kept / "state"
    assert runs.beginning("A", (2004, 2008)) is None


@pytest.fixture
def pnnl(runs, tmp_path, monkeypatch):
    """A case that has what is changed in PNNL's: an INPUT file, two tables of
    weather with their number of the record, a state on 2 x 3 cells, and the
    programs for the maps of the shading, of which only the words are there
    that are changed. No program runs: a map has the words of the last one."""
    (tmp_path / "INPUT").write_text(
        "[OPTIONS]\nShading = TRUE   # TRUE or FALSE\n"
        "Shading data path = there/Shadow\n\n[AREA]\n"
        "Center Latitude = 48\nCenter Longitude = -121\n"
        "Time Zone Meridian = -120\nExtreme North = 500\n"
        "Extreme West = 100\nNumber of Rows = 2\n"
        "Number of Columns = 3\nGrid spacing = 90\n\n[TIME]\n"
        "Model Start = 10/01/1970-00\nModel End = 09/30/1971-21\n\n"
        "[METEOROLOGY]\nMet File Path = LivnehForcing/\n\n"
        "[OUTPUT]\nOutput Directory = there/\n")
    for name in ("modelstate", "LivnehForcing", "program", "input/shadow"):
        (tmp_path / name).mkdir(parents=True)
    for name in ("Snow", "Soil"):
        np.arange(1, 19, dtype="<f4").tofile(
            tmp_path / "modelstate" / f"{name}.State.10.01.1970.bin")
    for name in ("data_north", "data_south"):
        (tmp_path / "LivnehForcing" / name).write_text("".join(
            f"{time:%m/%d/%Y-%H} {time:%m/%d/%Y-%H} {name}\n"
            for time in pd.date_range("1990-12-30", "1993-01-02", freq="3h")))
    for name, changes in runs.MENDED.items():
        words = "".join(f"{old}\n" for old, _ in changes)
        (tmp_path / "program" / f"{name}.c").write_text(words)
    for month in range(1, 13):
        (tmp_path / "input" / "shadow" / f"Shadow.{month:02d}.bin"
         ).write_text(words)
    monkeypatch.setattr(runs, "BASELINE", tmp_path / "INPUT")
    monkeypatch.setattr(runs, "CHI", tmp_path)
    monkeypatch.setattr(runs, "PROGRAMS", tmp_path / "program")
    basin = SimpleNamespace(
        tag=lambda day: f"{day:%m.%d.%Y}", start=datetime(1970, 10, 1),
        mask=np.array([[0, 1, 1], [1, 0, 1]], "u1"))

    def order(words, **_):
        example.orders.append([str(word) for word in words])
        if words[0] != "gcc":
            shutil.copy(f"{words[0]}.c", words[2])
    monkeypatch.setattr(runs.subprocess, "run", order)

    def example(name):
        folder = tmp_path / name
        folder.mkdir()
        return runs.example(basin, folder, 1992, 1992,
                            runs.RUNS[name].changed)
    example.orders = []
    return example


CLOCK = "Met File Path = weather/"


@pytest.mark.parametrize("name, changed, old_snow", [
    ("E_no_shading", ["Shading = FALSE"], True),
    ("E_clock", [CLOCK], True), ("E_mended", [CLOCK], False),
    ("E_mended_no_shading", ["Shading = FALSE", CLOCK], False),
    ("E_right_maps", ["Shading data path = shade/Shadow", CLOCK], False)])
def test_a_changed_example_is_the_example_otherwise(runs, pnnl, name,
                                                    changed, old_snow):
    old, new = pnnl("E"), pnnl(name)
    lines = [(folder / "INPUT").read_text().splitlines()
             for folder in (old, new)]
    assert "Shading = TRUE   # TRUE or FALSE" in lines[0]
    assert "Met File Path = LivnehForcing/" in lines[0]
    assert len(lines[0]) == len(lines[1])
    assert [" ".join(b.split("#")[0].split())
            for a, b in zip(*lines) if a != b] == changed
    # the weather is that of three hours later, from the first step to a day
    # after the last one
    assert (new / "weather").exists() == (CLOCK in changed)
    for path in new.glob("weather/*"):
        table = [line.split() for line in path.read_text().splitlines()]
        steps = pd.date_range("1991-10-01", "1992-10-01 21:00", freq="3h")
        assert table == [[f"{time:%m/%d/%Y-%H}",
                          f"{time + timedelta(hours=3):%m/%d/%Y-%H}",
                          path.name] for time in steps]
    # and no snow is left in the basin, where that is wanted
    for path in sorted((old / "state").iterdir()):
        a, b = (np.fromfile(folder / "state" / path.name, "<f4")
                for folder in (old, new))
        if not old_snow and path.name.startswith("Snow"):
            assert [*b] == [1, 0, 0, 0, 5, 0, 7, 0, 0, 0, 11, 0, 13, 0, 0,
                            0, 17, 0]
        else:
            assert [*a] == [*b] == [*range(1, 19)]
    assert runs.RUNS[name] == runs.RUNS["E"]._replace(
        changed=runs.RUNS[name].changed)


def test_the_maps_of_the_shading_are_made_by_mended_programs(runs, pnnl):
    folder = pnnl("E_right_maps")
    for name, changes in runs.MENDED.items():
        assert (folder / "shade" / f"{name}.c").read_text() == "".join(
            f"{new}\n" for _, new in changes)
    assert sorted(path.name for path in folder.glob("shade/Shadow.*")) == [
        f"Shadow.{month:02d}.bin" for month in range(1, 13)]
    assert (folder / "shade" / "Shadow.07.bin").read_text() == (
        folder / "shade" / "average_shadow_bin.c").read_text()
    assert not (folder / "again").exists()
    # the programs want the longitude before the latitude
    make = [order for order in pnnl.orders if order[0].endswith(
        "shade/make_shade_maps_bin")]
    assert [order[3:] for order in make] == [
        ["2", "3", "90", "-121", "48", "-120", "2000", f"{month}", "15", "1"]
        for month in range(1, 13)]


def test_two_scripts_mend_the_same_words(runs):
    """Nothing here runs the programs, so a place that is mended otherwise in
    one of the two scripts has to be seen in their words."""
    other = script("terrain_shading")
    assert runs.MENDED == {
        "make_shade_maps_bin": other.CHANGES["mended_all"],
        "average_shadow_bin": other.CHANGES_IN_THE_MEAN["mended_all"]}


def test_a_program_that_is_not_the_one_of_the_example_is_told(
        runs, pnnl, tmp_path):
    path = tmp_path / "input" / "shadow" / "Shadow.05.bin"
    path.write_text("another map")
    with pytest.raises(SystemExit, match="Shadow.05.bin is not made again"):
        pnnl("E_right_maps")


def test_words_that_a_program_no_longer_has_are_told(runs, pnnl, tmp_path):
    path = tmp_path / "program" / "make_shade_maps_bin.c"
    path.write_text(path.read_text().replace("57.29578", "2 * PI"))
    with pytest.raises(SystemExit, match=(
            r"make_shade_maps_bin.c does not have once: 57.29578")):
        pnnl("E_right_maps")


@pytest.fixture
def built(runs, pnnl, tmp_path, monkeypatch):
    """The INPUT file of a run that this package builds, in 3 lines more than
    the ones that the maps of the shading have to fit."""
    text = ("[OPTIONS]\nFormat = BIN\nShading = FALSE   # no shadows\n\n"
            "[AREA]\nExtreme North = {north}   # m\nExtreme West = 100\n"
            "Time Zone Meridian = {meridian}\nNumber of Rows = 2\n"
            "Number of Columns = 3\n")

    def build(path):
        folder = path.parent / "out" / "dhsvm"
        folder.mkdir(parents=True)
        (folder / "INPUT").write_text(text.format(**made.area))
        return folder, None
    monkeypatch.setattr(runs.t16, "build", build)

    def own_maps(folder, *given):
        made.given = given
        for month in range(1, 13):
            (folder / f"Shadow.{month:02d}.bin").touch()
    monkeypatch.setattr(runs.terrain_shading, "own_maps", own_maps)
    monkeypatch.setattr(runs.terrain_shading, "BASELINE", tmp_path / "INPUT")
    monkeypatch.setattr(runs, "grid", lambda *asked: SimpleNamespace(
        astype=lambda kind: (*asked, kind)))

    def made(name):
        (tmp_path / name).mkdir()
        ready, whole = runs.made(SimpleNamespace(
            configuration_of=lambda *_: {}), name, tmp_path / name, 1992, 1992,
            None)
        assert ready == tmp_path / name / "out" / "dhsvm"
        assert whole == ready.parent
        return (ready / "INPUT").read_text().splitlines()
    made.area, made.given = {"north": 500.004, "meridian": -120}, None
    return made


@pytest.mark.parametrize("name, maps", [
    ("C_pnnl_maps", "{}/input/shadow/Shadow"),
    ("C_right_maps", "shade/Shadow"), ("C_own_maps", "shade/Shadow"),
    ("A_right_maps", "shade/Shadow"), ("A_own_maps", "shade/Shadow")])
def test_an_input_with_terrain_shading_is_the_same_otherwise(
        t23, runs, built, tmp_path, name, maps):
    bare = t23.SHADED[name]
    old, new = built(bare), built(name)
    assert "Shading = FALSE   # no shadows" in old
    assert [line for line in new if line not in old] == [
        f"Skyview Data Path = {tmp_path}/input/shadow/SkyView.bin",
        "Shading Data Extension = bin",
        f"Shading Data Path = {maps.format(tmp_path)}",
        "Shading = TRUE # no shadows"]
    assert [line for line in old if line not in new] == [
        "Shading = FALSE   # no shadows"]
    shade = tmp_path / name / "out" / "dhsvm" / "shade"
    assert len([*shade.glob("Shadow.*")]) == (12 if maps[0] == "s" else 0)
    # the DEM of the example, its cells of 90 m, where it is, the meridian of
    # its clock, and eight steps a day
    assert built.given == ((("dem.bin", "<f4", float), 90, [48, -121, -120], 8)
                           if name.endswith("own_maps") else None)


def test_a_run_with_terrain_shading_begins_as_the_one_without_it(t23, runs):
    for name, bare in t23.SHADED.items():
        one, other = runs.RUNS[name], runs.RUNS[bare]
        assert set(one.changed) - set(other.changed) <= {
            "right_maps", "pnnl_maps", "own_maps"}
        assert set(other.changed) - set(one.changed) <= {"no_shading"}
        assert one._replace(rows=(), changed=()) == other._replace(
            rows=(), changed=())
        # a row begins cold a year before, so both have the same row
        assert set(one.rows) <= set(other.rows)


@pytest.mark.parametrize("area, said", [
    ({"north": 590}, "Extreme North is 590.0, and 500.0 for the maps"),
    ({"meridian": -105}, "Time Zone Meridian is -105.0, and -120.0 for")])
def test_maps_of_another_grid_or_another_clock_are_not_used(built, area,
                                                            said):
    built.area |= area
    assert "Shading = FALSE   # no shadows" in built("C")
    with pytest.raises(SystemExit, match=said):
        built("C_pnnl_maps")


@pytest.mark.parametrize("name, stamp", [
    ("E", "start"), ("E_no_shading", "start"), ("E_clock", "end"),
    ("E_mended", "end"), ("E_right_maps", "end"),
    ("E_mended_no_shading", "end")])
def test_wader_has_nothing_against_a_clock_that_was_put_right(
        runs, monkeypatch, name, stamp):
    asked = []
    monkeypatch.setattr(runs, "wader_rules", SimpleNamespace(
        results=lambda ready: None, rows=lambda basin, found: [],
        rules=lambda: set(), problems=lambda rows, basin, engine, stamp,
        only: asked.append((engine, stamp)) or []))
    assert runs.wader(name, None) == ([], [])
    assert asked == [("pnnl", stamp)]


HEAD = ("Date NetWaterIn1(mm) Precip(m) IExcess(m) Swq TotalET CanopyInt "
        "TotSoilMoist SnowVaporFlux CanopySnowVaporFlux PixelShortIn")


def kept(folder, first, last, **water):
    """What is kept of a run of DHSVM; ``water`` has columns of its balance
    as a function of the step, in m."""
    folder.mkdir(parents=True)
    steps = pd.date_range(datetime(first - 1, 10, 1), datetime(last, 10, 1),
                          freq="3h", inclusive="left")
    with gzip.open(folder / "Mass.Balance.gz", "wt") as out:
        print(HEAD, file=out)
        for i, time in enumerate(steps):
            print(f"{time:%m/%d/%Y-%H:%M:%S}", *(
                water.get(name, lambda i: 0)(i)
                for name in HEAD.split()[1:]), file=out)
    with gzip.open(folder / "Streamflow.Only.gz", "wt") as out:
        print('DATE "outlet_1"', file=out)
        for i, time in enumerate(steps):
            # 2 m3/s, and in the first step no number
            print(f"{time:%m.%d.%Y-%H:%M:%S}", 21600 if i else "", file=out)


def test_the_days_of_a_run(runs, tmp_path, monkeypatch):
    monkeypatch.setattr(runs, "WORK", tmp_path)
    monkeypatch.setitem(runs.RUNS, "A", runs.Run(
        "aorc", "defaults", "pyflwdir", ((1992, 1992), (1993, 1993)), True))
    many = {year: 8 * (366 if year == 1992 else 365)
            for year in (1991, 1992, 1993)}
    for row, year, before in (
            ((1992, 1992), 1991, 0), ((1992, 1992), 1992, many[1991]),
            ((1993, 1993), 1992, 7), ((1993, 1993), 1993, 7 + many[1992])):
        kept(runs.folder_of("kept", "A", row, (year, year)), year, year, **{
            "Precip(m)": lambda i: 0.001, "TotalET": lambda i: 0.0002,
            # snow that sublimates is less than nothing that comes in
            "SnowVaporFlux": lambda i: -0.0001,
            "CanopySnowVaporFlux": lambda i: -0.00005,
            "Swq": lambda i: 0.05,
            # 0.01 mm more in every step, on from the piece before
            "TotSoilMoist": lambda i, before=before: 0.5 + 1e-5 * (
                before + i)})
    found = runs.days_of("A")
    assert list(found.index) == list(pd.date_range("1991-10-01",
                                                   "1993-09-30"))
    # the first of October has seven steps with a flow, all of 2 m3/s
    assert found["flow_m3s"].to_numpy() == pytest.approx(2)
    assert found["precipitation_mm"].to_numpy() == pytest.approx(8)
    assert found["evapotranspiration_mm"].to_numpy() == pytest.approx(
        8 * 0.35)
    assert found["snow_mm"].to_numpy() == pytest.approx(50)
    # also over the end of a piece and of a row
    assert found["storage_change_mm"].to_numpy() == pytest.approx(0.08)


def test_the_days_of_a_row_that_goes_on(runs, tmp_path, monkeypatch):
    monkeypatch.setattr(runs, "WORK", tmp_path)
    row = 2004, 2004
    monkeypatch.setitem(runs.RUNS, "A_goes_on", runs.RUNS[
        "A_goes_on"]._replace(rows=(row,)))
    kept(runs.folder_of("kept", "A_goes_on", row, row), *row)
    found = runs.days_of("A_goes_on")
    assert list(found.index) == list(pd.date_range("2003-10-01",
                                                   "2004-09-30"))
    assert found["flow_m3s"].to_numpy() == pytest.approx(2)


PARTS = ("ActTransp.Story0", "ActTransp.Story1", "EvapCanopyInt.Story0",
         "EvapCanopyInt.Story1", "SoilEvap", "TotalET")


@pytest.mark.parametrize("too_much", [0, 0.1e-6])
def test_the_parts_of_the_evapotranspiration(runs, tmp_path, monkeypatch,
                                             too_much):
    monkeypatch.setattr(runs, "WORK", tmp_path)
    monkeypatch.setitem(runs.RUNS, "A", runs.Run(
        "aorc", "defaults", "pyflwdir", ((1993, 1993),), True))
    # m in a step: trees, below them, wet leaves of both, soil, all of it
    numbers = 4e-5, 3e-5, 2e-5, 1e-5, 5e-6, 1.05e-4 + too_much
    for year in (1992, 1993):
        folder = runs.folder_of("kept", "A", (1993, 1993), (year, year))
        kept(folder, year, year, TotalET=lambda i: numbers[-1],
             SnowVaporFlux=lambda i: -1e-5)
        steps = [*pd.date_range(datetime(year - 1, 10, 1), datetime(
            year, 10, 1), freq="3h")]
        with gzip.open(folder / "Aggregated.Values.gz", "wt") as out:
            print("Date", *PARTS, file=out)
            for time in steps:      # the last one says the step before again
                print(f"{time:%m/%d/%Y-%H:%M:%S}", *numbers, file=out)
    if too_much:
        with pytest.raises(SystemExit, match="A 1993: the parts are not"):
            runs.evaporated("A")
        return
    found = runs.evaporated("A")
    assert list(found) == [1993]            # the first year does not count
    in_a_year = {part: mm / (8 * 365) * 1000 for part, mm in
                 found[1993].items()}       # in thousandths of a mm a step
    assert in_a_year == pytest.approx({
        "transpired_by_trees_mm": 40, "transpired_below_trees_mm": 30,
        "off_wet_leaves_mm": 30, "from_soil_mm": 5, "from_snow_mm": 10,
        "total_mm": 115})


def test_the_sunlight_of_a_run(runs, t23, tmp_path, monkeypatch):
    monkeypatch.setattr(runs, "WORK", tmp_path)
    monkeypatch.setitem(runs.RUNS, "A", runs.Run(
        "aorc", "defaults", "pyflwdir", ((1993, 1993),), True))
    monkeypatch.setattr(t23, "RUNS", {"A": (1993, 1993)})
    monkeypatch.setattr(t23, "SPANS", {(1993, 1993): ("A",)})
    for year, october in ((1992, 1e6), (1993, 100)):
        kept(runs.folder_of("kept", "A", (1993, 1993), (year, year)), year,
             year, PixelShortIn=lambda i, october=october: (
                 october if i < 8 * 31 else 2 * october))
    row, = runs.sunlight()["sunlight"]
    assert row["run"] == "A" and row["years"] == "1993-1993"
    assert list(row)[2:] == ["year", *t23.MONTHS]
    assert row["October"] == 100 and row["November"] == 200
    assert row["September"] == 200
    # each step counts once, and the first year does not count
    assert row["year"] == pytest.approx((31 * 100 + 334 * 200) / 365, abs=0.05)


def test_a_piece_that_lacks_a_step_stops_the_days(runs, tmp_path,
                                                  monkeypatch):
    monkeypatch.setattr(runs, "WORK", tmp_path)
    monkeypatch.setitem(runs.RUNS, "B", runs.Run(
        "aorc", "pnnl", "pyflwdir", ((1992, 1992),), True))
    for year in (1991, 1992):
        folder = runs.folder_of("kept", "B", (1992, 1992), (year, year))
        kept(folder, year, year)
    for name in ("Mass.Balance.gz", "Streamflow.Only.gz"):
        with gzip.open(folder / name, "rt") as inp:
            lines = inp.readlines()
        with gzip.open(folder / name, "wt") as out:
            out.writelines(lines[:400] + lines[401:])
    with pytest.raises(SystemExit, match="a day without its 8 steps"):
        runs.days_of("B")


# -------------------------- the page with the gauge --------------------
def hours(first, every, many):
    return np.datetime64(first, "s") + np.arange(many) * np.timedelta64(
        every * 3600, "s")


@pytest.mark.parametrize("shorter", ["the run", "the gauge"])
def test_the_second_reader_of_a_page_adds_steps_up_to_days(shorter):
    """A gauge has days and a run has steps of 3 h, or the gauge hours."""
    steps = hours("2012-10-01", 3, 5 * 8)
    long = hours("2012-10-01", 24, 6)       # a day that the steps lack
    fine, coarse = np.arange(1.0, 41), 100 * np.arange(1.0, 7)
    fine[9] = np.nan                        # in the second day
    coarse[3] = np.nan                      # the fourth day
    steps, fine = np.delete(steps, 17), np.delete(fine, 17)     # the third
    shared = script("report_again").shared
    if shorter == "the run":
        times, short, days = shared(steps, fine, long, coarse)
    else:
        times, days, short = shared(long, coarse, steps, fine)
    assert [*times] == [long[0], long[4]]
    assert [*short] == [sum(range(1, 9)), sum(range(33, 41))]
    assert [*days] == [100, 500]


def test_steps_of_the_same_length_stay_as_they_are():
    steps = hours("2012-10-01", 3, 16)
    times, new, old = script("report_again").shared(
        steps[:12], np.arange(12.0), steps[4:], np.arange(12.0))
    assert [*times] == [*steps[4:12]]
    assert [*new] == [*range(4, 12)] and [*old] == [*range(8)]


def test_the_second_reader_has_a_column_for_each_year_of_the_page(
        monkeypatch):
    """The gauge of the first place begins in the second year of the run, that
    of the other place ends there. The page has a column for each year that
    one of them has a part of, those of the first place before the others."""
    reader = script("report_again")
    begin, days = np.datetime64("2011-10-01", "s"), hours("2011-10-01", 24,
                                                          3 * 365)
    flow = np.arange(1.0, len(days) + 1)
    places = [(name, 1, 1, None, days[part], share * flow[part], flow[part])
              for name, share, part in (("late", 1.1, slice(400, None)),
                                        ("early", 0.8, slice(500)))]
    monkeypatch.setattr(reader.Case, "pairs", lambda self: [
        ("dhsvm", "a gauge", places, begin, None),
        ("dhsvm", "the first of them", places[:1], begin, None)])
    case = object.__new__(reader.Case)
    case.report = {"leave_out_days": 0}
    made, none = case.flows(), reader.NONE
    assert [*dict.fromkeys(name for *_, times, new, old in places
                           for name in page.by_year(SimpleNamespace(
                               new=pd.Series(new, times),
                               other=pd.Series(old, times)), begin))] == [
        "Oct 2012 to Sep 2013", "Oct 2013 to Sep 2014", "Oct 2011 to Sep 2012"]

    def rounded(row):
        return [value if value == none else round(value, 6) for value in row]
    assert [rounded(row[4:-4]) for row in made["flow_1"]] == [
        [10, 10, none], [-20, none, -20]]
    assert [rounded(row[4:-4]) for row in made["flow_2"]] == [[10, 10]]
    months = {month: rounded(row) for month, *row in made["flow_1_months"]}
    assert len(months) == 36
    assert [months[month] for month in ("2011-12", "2012-12", "2013-12")] == [
        [none, -20], [10, -20], [10, none]]
