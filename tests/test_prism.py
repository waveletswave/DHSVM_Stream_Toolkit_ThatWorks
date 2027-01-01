"""PRISM: the hours of another source brought to the sums of its months, and
what is refused. A server on this computer stands in for PRISM's."""

import io
import json
import zipfile
from dataclasses import replace
from datetime import datetime, timedelta, timezone

import numpy as np
import pytest
import rasterio
import yaml
from pyproj import Transformer
from rasterio.transform import from_origin
from test_config import changed, problems
from test_downloads import Server
from test_forcing import (FORCING, GRID, UNITS_IN_FILE, X, Y, raster,
                          weather)
from test_standard_case import case as small_case
from test_standard_case import same

from forktail import downloads, prism
from forktail.config import Period, parse_config, template_text
from forktail.downloads import DownloadError
from forktail.forcing import ForcingError, add_forcing
from forktail.standard_case import FORCING_VALUES, read_case, write_case

UTC = timezone.utc
HOUR = timedelta(hours=1)
NOON = datetime(2016, 5, 31, 12, tzinfo=UTC)    # where PRISM's June begins
JUNE = Period(datetime(2016, 6, 1, tzinfo=UTC),
              datetime(2016, 7, 1, tzinfo=UTC), HOUR)
TWO_MONTHS = 61 * 24            # from May 31 to July 31, each at 12 UTC
# The cells of PRISM around the small case: its centres are whole multiples
# of 30 arc seconds, counted here from the equator and from Greenwich
TOP, LEFT = 4240, -10050
SHAPE = (40, 50)
OLD = {"type": "an81/r1503", "version": "M3", "created": "20161228-1710"}


# ----------------------------- the server ------------------------------
def write_map(folder, month, values, top=TOP, left=LEFT, said=OLD,
              size=1 / 120, crs="EPSG:4269", none=-9999, drop=()):
    """Write the file of a month as PRISM sends it. ``values`` are mm, one
    for all cells of a part of the map or one for each of them."""
    name = f"prism_ppt_us_30s_{month}"
    numbers = np.broadcast_to(np.asarray(values, "float32"), SHAPE)
    image = io.BytesIO()
    with rasterio.open(
            image, "w", driver="GTiff", count=1, dtype="float32",
            height=SHAPE[0], width=SHAPE[1], crs=crs, nodata=none,
            transform=from_origin((left - 0.5) / 120, (top + 0.5) / 120,
                                  size, size)) as out:
        out.write(numbers, 1)
    words = "".join(f"PRISM_DATASET_{key}: {value}\n" for key, value in {
        "FILENAME": f"adj_best_{name}.bil", "CREATE_DATE": said["created"],
        "TYPE": said["type"], "VERSION": said["version"]}.items())
    folder.mkdir(exist_ok=True)
    with zipfile.ZipFile(folder / month, "w") as archive:
        for ending, content in {
                ".info.txt": words, ".stn.csv": "ID,NAME\n",
                ".tif": image.getvalue()}.items():
            if ending not in drop:
                archive.writestr(name + ending, content)
    return folder / month


@pytest.fixture
def server(tmp_path, monkeypatch):
    """PRISM with 90 mm in June, 30 mm in July 2016 and no month after it."""
    monkeypatch.setattr(downloads, "WAIT", 0)
    folder = tmp_path / "prism"
    write_map(folder, "201606", 90)
    write_map(folder, "201607", 30)
    (folder / "201608").write_text(
        "Invalid date: 201608\nValid month ranges for the given year are 1 "
        "to 7 ")
    with Server(folder) as running:
        monkeypatch.setattr(prism, "ADDRESS", running.address.rstrip("/"))
        yield running


def showers(count=TWO_MONTHS, start=NOON, **other):
    """Rain in every fifth hour, never twice the same in a row."""
    rain = np.where(np.arange(count) % 5 == 0,
                    0.1 * (1 + np.arange(count) % 7), 0)
    return weather(count, start, precipitation=rain, **other)


def forced(tmp_path, values=None, when=JUNE, start=NOON, place=None,
           asked="prism", cache=None, case=None, **more):
    """The small case with a grid of 2 by 2 cells of 5 km around it, whose
    precipitation is brought to PRISM, and what is said. The file begins with
    PRISM's June and ends with its July."""
    place = {**dict(west=X - 2000, north=Y + 1500, dx=5000, dy=5000),
             **(place or {})}
    raster(tmp_path / "met.nc", showers() if values is None else values,
           start=start, **place)
    case, said = case or small_case(), []
    if asked:
        more["monthly_precipitation"] = asked
    options = parse_config(changed("forcing", {**GRID, **more}),
                           tmp_path).forcing
    notes = add_forcing(case, options, when, cache=cache or tmp_path / "cache",
                        say=said.append)
    return case, "\n".join(said + notes)


def rain_of(case):
    """The precipitation in the cells that serve the basin."""
    return case.forcing.points(case.grid.crs).values["precipitation"]


def refused(tmp_path, *said, by=ForcingError, **more):
    with pytest.raises(by) as exc:
        forced(tmp_path, **more)
    for text in said:
        assert text in str(exc.value)
    return str(exc.value)


def asked(server):
    return [path.strip("/") for _, path in server.asked]


# ------------------------------ the months -----------------------------
@pytest.mark.parametrize("moment, month", [
    ("2017-01-31T11:59:59", "2017-01"), ("2017-01-31T12:00:00", "2017-02"),
    ("2016-12-31T12:00:00", "2017-01"), ("2016-12-31T11:00:00", "2016-12"),
    ("2016-02-29T11:30:00", "2016-02"), ("2016-02-29T12:00:00", "2016-03"),
    ("1968-12-31T12:00:00", "1969-01")])
def test_the_month_of_a_moment(moment, month):
    found = prism.month_of(np.datetime64(moment, "s"))
    assert str(found) == month
    assert prism.begins(found) <= np.datetime64(moment) < prism.begins(
        found + np.timedelta64(1, "M"))


def test_where_a_month_begins():
    assert prism.begins(np.datetime64("2017-03")) == np.datetime64(
        "2017-02-28T12")
    assert prism.begins(np.datetime64("2016-03")) == np.datetime64(
        "2016-02-29T12")


def test_the_hours_add_up_to_the_month(server, tmp_path):
    """Every hour of June keeps its share of the month."""
    values = showers()
    rain = values["precipitation"]
    june = rain[:30 * 24]           # from May 31, 12 UTC to June 30, 12 UTC
    july = rain[30 * 24:]
    case, said = forced(tmp_path)
    found = rain_of(case)
    assert found.shape == (30 * 24, 1)
    # the period begins 12 hours after PRISM's June, and its last 12 hours
    # are in PRISM's July
    assert found[:-12, 0] == pytest.approx(june[12:] * 90 / june.sum(),
                                           rel=1e-12)
    assert found[-12:, 0] == pytest.approx(july[:12] * 30 / july.sum(),
                                           rel=1e-12)
    assert found[:-12].sum() + (june[:12] * 90 / june.sum()
                                ).sum() == pytest.approx(90)
    assert "brought to the monthly sums of PRISM" in said
    assert "2 maps of PRISM" in said
    record = case.forcing.record["monthly_precipitation"]
    assert list(record["months"]) == ["2016-06", "2016-07"]
    first = record["months"]["2016-06"]
    assert first.pop("times") == pytest.approx([90 / june.sum()] * 2)
    assert first == pytest.approx({
        "source_mm": june.sum(), "prism_mm": 90, "case_mm": 90})
    assert record["left_as_they_are"] == {}
    assert case.forcing.settings["monthly_precipitation"] == "prism"


def test_the_month_that_changes_most(server, tmp_path):
    """Is named where there is more than one: a single gauge can make the
    month of PRISM in a small basin, and there it is seen first. What counts
    is the change in the period: 12 hours of July are in JUNE."""
    rain = showers()["precipitation"]
    june, july = rain[:30 * 24].sum(), rain[30 * 24:].sum()
    write_map(tmp_path / "prism", "201607", 200)
    assert 200 - july > 90 - june > 0
    _, said = forced(tmp_path)
    assert ("the month that changes most is 2016-06, from "
            f"{june:.1f} to 90.0 mm") in said
    _, said = forced(tmp_path, when=Period(
        JUNE.start, JUNE.end + 30 * 24 * HOUR, HOUR))
    assert ("the month that changes most is 2016-07, from "
            f"{july:.1f} to 200.0 mm") in said
    _, said = forced(tmp_path, when=Period(
        JUNE.start, JUNE.start + 20 * 24 * HOUR, HOUR))
    assert "brought to the monthly sums of PRISM" in said
    assert "changes most" not in said


def test_nothing_but_the_precipitation_changes(server, tmp_path):
    with_, _ = forced(tmp_path)
    without, _ = forced(tmp_path, asked=None)
    for name in FORCING_VALUES:
        same_ = (with_.forcing.values[name].tobytes()
                 == without.forcing.values[name].tobytes())
        assert same_ == (name != "precipitation")


@pytest.mark.parametrize("key", [None, "as_is"])
def test_without_it_prism_is_not_asked(key, server, tmp_path):
    case, said = forced(tmp_path, asked=key)
    assert rain_of(case)[:, 0] == pytest.approx(
        showers()["precipitation"][12:12 + 30 * 24])
    assert not server.asked and "PRISM" not in said
    write_case(case, tmp_path / "case")
    manifest = (tmp_path / "case" / "manifest.json").read_text()
    assert "monthly_precipitation" not in manifest
    assert "prism" not in manifest.lower()


def test_an_hour_is_the_same_in_every_period(server, tmp_path):
    """Also in one that has only a part of the month."""
    whole = rain_of(forced(tmp_path)[0])
    start = JUNE.start + 100 * HOUR
    part = rain_of(forced(tmp_path, when=Period(
        start, start + 48 * HOUR, HOUR))[0])
    assert part.tobytes() == whole[100:148].tobytes()
    assert part.sum() > 1


def test_a_storm_in_the_last_night_of_a_month(server, tmp_path):
    """The hour that ends at 12 UTC on June 30 is the last of PRISM's June,
    and the next one the first of its July."""
    rain = np.zeros(TWO_MONTHS)
    rain[[10, 30 * 24 - 1, 30 * 24, 1000]] = 10, 20, 5, 1
    case, _ = forced(tmp_path, weather(TWO_MONTHS, NOON, precipitation=rain))
    found = rain_of(case)[:, 0]
    # June has 30 mm with the 10 mm before the period, and PRISM 90
    assert found[30 * 24 - 13] == pytest.approx(60)
    assert found[30 * 24 - 12] == pytest.approx(5 * 30 / 6)
    assert np.count_nonzero(found) == 2


def test_an_interval_belongs_to_the_month_of_its_middle(server, tmp_path):
    """Intervals of 8 hours from midnight on: the one from 8 to 16 UTC has
    its middle at 12, where the new month begins."""
    count = 61 * 3 + 3
    step, start = 8 * HOUR, datetime(2016, 5, 31, tzinfo=UTC)
    rain = np.ones(count)
    case, _ = forced(
        tmp_path, weather(count, start, step, precipitation=rain),
        when=Period(datetime(2016, 6, 1, tzinfo=UTC),
                    datetime(2016, 7, 1, tzinfo=UTC), step), start=start,
        place={"step": step})
    found = rain_of(case)[:, 0]
    assert found[:-2] == pytest.approx(90 / 90)
    assert found[-2:] == pytest.approx(30 / 93)


# ------------------------------ the cells ------------------------------
def around(x, y, crs="EPSG:32617"):
    """The cell of a map that a place lies in, as its row and column."""
    lon, lat = Transformer.from_crs(crs, "EPSG:4269", always_xy=True
                                    ).transform(x, y)
    return TOP - round(lat * 120), round(lon * 120) - LEFT


def test_the_basin_has_the_sum_of_prism(server, tmp_path):
    """Two cells of the source serve the basin, and the map differs from cell
    to cell: each gets the mean over its own part of the basin."""
    case = small_case()
    grid = case.grid = replace(case.grid, dx=900.0, dy=900.0)
    values = 60 + 7 * np.arange(SHAPE[1]) + 3 * np.arange(SHAPE[0])[:, None]
    write_map(server.folder, "201606", values)
    # the border of the two lies between two columns of the basin
    middle = grid.west + grid.dx * 2
    forced(tmp_path, case=case, place=dict(
        west=middle - 5000, dx=10000, north=Y, dy=10000))
    points = case.forcing.points(grid.crs)
    assert len(points.names) == 2
    x, y = grid.centres(*np.nonzero(case.fields["basin_mask"].values == 1))
    wanted = np.array([values[around(*place)] for place in zip(x, y)])
    record = case.forcing.record["monthly_precipitation"]["months"]["2016-06"]
    assert record["prism_mm"] == pytest.approx(wanted.mean(), rel=1e-6)
    assert record["case_mm"] == pytest.approx(wanted.mean(), rel=1e-6)
    sums = points.values["precipitation"][:-12].sum(axis=0)
    was = showers()["precipitation"]
    sums += was[:12].sum() / was[12:30 * 24].sum() * sums
    for cell, side in enumerate((x < middle, x > middle)):
        assert sums[cell] == pytest.approx(wanted[side].mean(), rel=1e-6)
    assert len(set(wanted)) > 5 and sums[1] > sums[0] + 5


def test_the_basin_lies_where_prism_has_nothing(server, tmp_path):
    row, col = around(X, Y)
    values = np.full(SHAPE, 90.0)
    values[row - 2:row + 3, col - 5:col + 3] = -9999
    values[row, col + 3] = 45       # 3 cells away, and each is 0.8 as wide
    values[row - 3, col] = 200      # as it is high
    write_map(server.folder, "201606", values)
    refused(tmp_path, "PRISM has no precipitation for 100.0% of the basin",
            "missing_in_basin", by=DownloadError)
    case, said = forced(tmp_path, missing_in_basin="nearest")
    record = case.forcing.record["monthly_precipitation"]["months"]
    assert record["2016-06"]["prism_mm"] == pytest.approx(45)
    assert "100.0% of the basin lies where PRISM has no" in said
    # nothing near enough
    values[:] = -9999
    write_map(server.folder, "201606", values)
    refused(tmp_path, "up to 32 cells", by=DownloadError,
            missing_in_basin="nearest", cache=tmp_path / "other")


def test_a_basin_beside_the_map(server, tmp_path):
    """The map that PRISM sends ends at the last degree it has."""
    write_map(server.folder, "201606", 90, left=LEFT + 1000)
    refused(tmp_path, "covers the land of the conterminous United States",
            by=DownloadError)


# ----------------- what one number for a month cannot do ---------------
def with_rain(**amounts):
    """Dry but for these hours after NOON: {"h10": mm}."""
    rain = np.zeros(TWO_MONTHS)
    for hour, amount in amounts.items():
        rain[int(hour[1:])] = amount
    return weather(TWO_MONTHS, NOON, precipitation=rain)


def test_a_dry_month_stays_dry(server, tmp_path):
    """PRISM has 90 mm in June, and the source nothing."""
    case, said = forced(tmp_path, with_rain(h1000=10))
    assert not rain_of(case).any()
    assert "90.0 mm below PRISM" in said and "in 2016-06" in said
    june = case.forcing.record["monthly_precipitation"]["months"]["2016-06"]
    assert june == {"source_mm": 0, "prism_mm": pytest.approx(90),
                    "case_mm": 0, "times": None}


def test_a_month_without_rain_in_prism_is_dry(server, tmp_path):
    write_map(server.folder, "201606", 0)
    case, said = forced(tmp_path)
    assert not rain_of(case)[:-12].any() and rain_of(case)[-12:].any()
    assert "below PRISM" not in said


def test_no_hour_is_multiplied_by_more_than_ten(server, tmp_path):
    """The source has 6 mm in June, a fifteenth of PRISM's 90."""
    case, said = forced(tmp_path, with_rain(h100=4, h200=2, h1000=10))
    assert rain_of(case)[[100 - 12, 200 - 12], 0] == pytest.approx([40, 20])
    june = case.forcing.record["monthly_precipitation"]["months"]["2016-06"]
    assert june["case_mm"] == pytest.approx(60)
    assert june["times"] == pytest.approx([10, 10])
    assert "multiplied by more than 10" in said
    assert "30.0 mm below PRISM" in said
    # 10 mm are a ninth of it: nothing is missing
    case, said = forced(tmp_path, with_rain(h100=8, h200=2, h1000=10))
    assert rain_of(case).sum() == pytest.approx(90)
    assert "below PRISM" not in said


def test_no_hour_goes_over_what_a_case_can_have(server, tmp_path):
    write_map(server.folder, "201606", 900)
    case, said = forced(tmp_path, with_rain(h100=100, h200=50, h1000=10))
    assert rain_of(case)[[100 - 12, 200 - 12], 0] == pytest.approx([400, 200])
    assert case.problems() == [] and "300.0 mm below PRISM" in said


# ------------------------- hours that are not there --------------------
def test_a_file_that_has_the_period_and_no_more(server, tmp_path):
    """Its June lacks the first 12 hours of PRISM's, and of July it has 12."""
    values = showers(30 * 24, JUNE.start)
    june = values["precipitation"][:-12]
    case, said = forced(tmp_path, values, start=JUNE.start)
    found = rain_of(case)[:, 0]
    assert found[:-12] == pytest.approx(june * 90 / june.sum())
    assert found[-12:] == pytest.approx(values["precipitation"][-12:])
    assert "lacks up to 12 hours of 2016-06" in said
    assert ("12 hours of the period lie in 2016-07 as PRISM counts it" in said
            and "the grid in met.nc does not have all of that month" in said)
    record = case.forcing.record["monthly_precipitation"]
    assert record["left_as_they_are"] == {"2016-07": 12}
    assert record["hours_that_the_source_lacks"] == {"2016-06": 12}
    assert list(record["months"]) == ["2016-06"]


def test_a_month_that_the_source_has_only_in_part(server, tmp_path):
    """25 hours are missing, one more than is allowed."""
    for hours, stops in ((24, False), (25, True)):
        start = NOON + hours * HOUR
        when = Period(start, start + 240 * HOUR, HOUR)
        values = showers(TWO_MONTHS - hours, start)
        if stops:
            refused(tmp_path, "lacks 25 hours of 2016-06 as PRISM counts it",
                    "from 2016-05-31 12:00 UTC to 2016-06-30 12:00 UTC",
                    values=values, start=start, when=when)
        else:
            forced(tmp_path, values, when, start)


def test_gaps_outside_of_the_period(server, tmp_path):
    """They are filled as those in it, or count as hours that lack."""
    when = Period(JUNE.start, JUNE.start + 240 * HOUR, HOUR)
    values = showers()
    rain = values["precipitation"]
    rain[400:430] = np.nan          # 30 hours, after the period
    refused(tmp_path, "lacks 30 hours of 2016-06", values=values, when=when)
    case, said = forced(tmp_path, values, when, fill_gaps_up_to=30)
    line = np.interp(np.arange(400, 430), [399, 430], rain[[399, 430]])
    total = np.nansum(rain[:30 * 24]) + line.sum()
    assert rain_of(case)[:, 0] == pytest.approx(rain[12:252] * 90 / total)
    rain[410:430] = 0
    case, said = forced(tmp_path, values, when)
    assert "lacks up to 10 hours of 2016-06" in said
    assert rain_of(case).sum() > 0


def test_a_month_that_prism_does_not_have(server, tmp_path):
    """The period may have at most a day of it. No hour of it is changed."""
    values = showers()
    end = datetime(2016, 7, 31, 12, tzinfo=UTC)
    later = Period(JUNE.start, end + 24 * HOUR, HOUR)
    values = showers(TWO_MONTHS + 31 * 24)
    case, said = forced(tmp_path, values, later)
    assert rain_of(case)[-24:, 0] == pytest.approx(
        values["precipitation"][TWO_MONTHS:TWO_MONTHS + 24])
    assert "24 hours of the period lie in 2016-08" in said
    assert "PRISM does not have it" in said
    refused(tmp_path, "PRISM does not have the precipitation of 2016-08",
            "25 hours of it", "from 2016-07-31 12:00 UTC on",
            values=values, by=DownloadError,
            when=Period(JUNE.start, end + 25 * HOUR, HOUR))


def test_the_clock_and_the_stamps_of_a_file(server, tmp_path):
    """The same weather on another clock, stamped at the start."""
    one = rain_of(forced(tmp_path)[0])
    values = showers()
    raster(tmp_path / "other.nc", values, X - 2000, Y + 1500, 5000, 5000,
           start=NOON - 5 * HOUR, stamp="start")
    options = parse_config(changed("forcing", {
        **GRID, "path": "other.nc", "utc_offset_hours": -5, "stamp": "start",
        "monthly_precipitation": "prism"}), tmp_path).forcing
    case = small_case()
    add_forcing(case, options, JUNE, cache=tmp_path / "cache", say=print)
    assert rain_of(case) == pytest.approx(one, rel=1e-12)


# ----------------------------- the download ----------------------------
def test_each_month_is_fetched_once(server, tmp_path):
    case, said = forced(tmp_path)
    assert asked(server) == ["201606", "201607"]
    assert "fetching the precipitation of 2 months, 2016-06 to 2016-07" in said
    again, said = forced(tmp_path)
    assert asked(server) == ["201606", "201607"] and "fetching" not in said
    assert rain_of(again).tobytes() == rain_of(case).tobytes()
    # another basin needs no other file
    other = small_case()
    other.grid = replace(other.grid, west=other.grid.west + 9000)
    forced(tmp_path, case=other, missing_in_basin="nearest")
    assert asked(server) == ["201606", "201607"]


def test_where_the_precipitation_came_from(server, tmp_path):
    case, _ = forced(tmp_path)
    source = case.sources["prism_2016"]
    assert "forcing" in case.sources
    assert case.forcing.sources == ("forcing", "prism_2016")
    assert source.version == "an81/r1503 M3"
    assert "Oregon State University" in source.licence
    assert len(source.sha256) == 64 and source.retrieved[:2] == "20"
    write_case(case, tmp_path / "case")
    again = read_case(tmp_path / "case")
    same(case, again)
    assert (again.forcing.record, again.forcing.settings) == (
        case.forcing.record, case.forcing.settings)


@pytest.mark.parametrize("text", [
    "You have tried to download this file more than twice in one day",
    "<html><body>Service unavailable</body></html>"])
def test_what_prism_says_instead_of_a_map(text, server, tmp_path):
    """It comes with the status of a success. PRISM is not asked again."""
    (server.folder / "201607").write_text(text)
    said = refused(tmp_path, text, "2 times in 24 hours", "tomorrow",
                   by=DownloadError)
    assert "the folders prism-* from the cache" in said
    assert asked(server) == ["201606", "201607"]
    assert len(list((tmp_path / "cache").iterdir())) == 1
    # the day after it goes on from there
    write_map(server.folder, "201607", 30)
    forced(tmp_path)
    assert asked(server) == ["201606", "201607", "201607"]
    assert len(list((tmp_path / "cache").glob("prism-*"))) == 2


def test_a_busy_server_is_asked_twice(server, tmp_path):
    server.busy = 1
    forced(tmp_path)
    assert asked(server) == ["201606", "201606", "201607"]
    server.asked.clear()
    server.busy = 2
    refused(tmp_path, "503", by=DownloadError, cache=tmp_path / "other")
    assert asked(server) == ["201606", "201606"]


def test_a_damaged_file(server, tmp_path):
    path = server.folder / "201606"
    content = bytearray(path.read_bytes())
    at = content.index(b"adj_best")
    content[at:at + 8] = b"xxxxxxxx"
    path.write_bytes(content)
    refused(tmp_path, "came damaged", by=DownloadError)


@pytest.mark.parametrize("change, said", [
    (dict(size=1 / 24), "not laid out as"),
    (dict(crs="EPSG:4326"), "not laid out as"),
    (dict(none=-1), "not laid out as"),
    (dict(left=LEFT + 0.5), "not laid out as"),
    (dict(drop=(".tif",)), "holds 0 files *.tif"),
    (dict(drop=(".info.txt",)), "holds 0 files *.info.txt"),
    (dict(values=-5), "precipitation below 0")])
def test_a_map_that_is_laid_out_in_another_way(change, said, server,
                                               tmp_path):
    write_map(server.folder, "201606", **{"values": 90, **change})
    refused(tmp_path, said, by=DownloadError)


def test_maps_that_can_still_change(server, tmp_path, monkeypatch):
    """PRISM makes the map of a month anew until the seventh month after."""
    _, said = forced(tmp_path)
    assert "can still change" not in said
    for path in (tmp_path / "cache").glob("prism-*/record.json"):
        record = json.loads(path.read_text())
        record["fetched"] = "2017-01-20" + record["fetched"][10:]
        path.write_text(json.dumps(record))
    _, said = forced(tmp_path)
    assert "Those of 2016-07 to 2016-07 were fetched before" in said


def test_maps_that_were_made_in_two_ways(server, tmp_path):
    write_map(server.folder, "201607", 30, said={
        "type": "an91/r2112", "version": "M4", "created": "20220301-0101"})
    case, said = forced(tmp_path)
    assert ("an81 from 2016-06, which follows the mean of 1981-2010, an91 "
            "from 2016-07, which follows the mean of 1991-2020") in said
    assert case.sources["prism_2016"].version == "an81/r1503 M3, an91/r2112 M4"


# --------------------------- the configuration -------------------------
def test_the_key_in_the_configuration(tmp_path):
    for form, value in ((GRID, None), (GRID, "as_is"), (GRID, "prism"),
                        ({"form": "aorc"}, "prism")):
        more = {} if value is None else {"monthly_precipitation": value}
        options = parse_config(changed("forcing", {**form, **more}),
                               tmp_path).forcing
        assert options.monthly_precipitation == (value or "as_is")


@pytest.mark.parametrize("section, said", [
    ({**GRID, "monthly_precipitation": "daymet"},
     "must be one of as_is, prism, got 'daymet'"),
    ({**FORCING, "monthly_precipitation": "prism"},
     "is not used with form: stations")])
def test_one_mistake_in_the_key(section, said, tmp_path):
    found = problems(changed("forcing", section), tmp_path)
    assert len(found) == 1
    assert found[0].startswith("forcing.monthly_precipitation: ")
    assert said in found[0]


def test_the_template_names_the_key(tmp_path):
    text = template_text()
    assert yaml.safe_load(text)["forcing"] == {"form": "aorc"}
    line = "  # monthly_precipitation: as_is"
    assert text.count(line) == 1
    with_ = text.replace(line, "  monthly_precipitation: prism ")
    assert yaml.safe_load(with_)["forcing"] == {
        "form": "aorc", "monthly_precipitation": "prism"}


def test_many_cells_of_the_basin_in_one_of_prism(server, tmp_path):
    """The common case: a cell of PRISM counts as often as the basin has
    cells in it, and not once."""
    case = small_case()
    grid = case.grid = replace(case.grid, dx=300.0, dy=300.0)
    values = 60 + 7 * np.arange(SHAPE[1]) + 3 * np.arange(SHAPE[0])[:, None]
    write_map(server.folder, "201606", values)
    forced(tmp_path, case=case)
    x, y = grid.centres(*np.nonzero(case.fields["basin_mask"].values == 1))
    wanted = [values[around(*place)] for place in zip(x, y)]
    assert len(set(wanted)) < len(wanted)
    assert np.mean(wanted) != pytest.approx(np.mean(list(set(wanted))))
    june = case.forcing.record["monthly_precipitation"]["months"]["2016-06"]
    assert june["prism_mm"] == pytest.approx(np.mean(wanted), rel=1e-6)


def test_a_file_with_the_rate_of_the_rain(server, tmp_path):
    """The hours outside of the period are in the unit of the file too."""
    when = Period(JUNE.start, JUNE.start + 240 * HOUR, HOUR)
    one = rain_of(forced(tmp_path, when=when)[0])
    values = showers()
    values["precipitation"] = values["precipitation"] / 3600
    two = rain_of(forced(tmp_path, values, when, place={"units": {
        **UNITS_IN_FILE, "P": "kg m-2 s-1"}})[0])
    assert two == pytest.approx(one, rel=1e-9)
