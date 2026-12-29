"""EF5's grids of precipitation, evapotranspiration and temperature."""

from dataclasses import replace
from datetime import datetime, timedelta, timezone

import numpy as np
import pytest
import rasterio
from test_forcing import (START, STATION, forced, gridded, options, period,
                          table, weather)
from test_standard_case import case as small_case

from casewright.ef5.forcing import (cold_share, frequency, mean_rain,
                                    on_the_basin, write_forcing)
from casewright.ef5.grids import (COMPRESSION, NODATA, PLANAR_CONFIGURATION,
                                  TILE_WIDTH, tiff_tags)
from casewright.ef5.terrain import EF5Error
from casewright.evapotranspiration import NAME, add_evapotranspiration
from casewright.forcing import add_forcing

UTC = timezone.utc
HOUR = timedelta(hours=1)
LAPSE = -0.0065                 # degC/m


def rainy(count=24, **hours):
    """Weather with rain in mm in some hours only: h13=7.2."""
    rain = np.zeros(count)
    for name, amount in hours.items():
        rain[int(name[1:])] = amount
    return weather(count, precipitation=rain)


def ready(case):
    add_evapotranspiration(case)
    return case


def read(path):
    with rasterio.open(path) as src:
        return src.read(1)


def written(folder, kind):
    """{name of a file: its one number in the basin}, and that there is
    one."""
    inside = small_case().fields["basin_mask"].values == 1
    found = {}
    for path in sorted((folder / kind).iterdir()):
        values = read(path)
        assert (values[~inside] == NODATA).all()
        assert (values[inside] == values[inside][0]).all()
        found[path.name] = float(values[inside][0])
    return found


# ----------------------------- the times -------------------------------
@pytest.mark.parametrize("stamp, clock", [("end", -5), ("start", 5.5)])
@pytest.mark.parametrize("hours, name, rate", [
    # the hour from 13:00 to 14:00 UTC
    (1, "precip_2016060114.tif", 7.2), (3, "precip_2016060115.tif", 2.4)])
def test_an_hour_of_rain_is_in_the_step_that_holds_it(
        hours, name, rate, stamp, clock, tmp_path):
    case, _ = forced(tmp_path, rainy(h13=7.2), wind_height_m=10, stamp=stamp,
                     utc_offset_hours=clock,
                     table_=dict(stamp=stamp, clock=clock))
    when = period(24 // hours, step=hours * HOUR)
    write_forcing(ready(case), when, tmp_path / "ef5")
    found = written(tmp_path / "ef5", "precip")
    assert len(found) == 24 // hours
    # the first step ends one step after the start, the last with the period
    ends = [START + (i + 1) * when.timestep for i in range(when.steps)]
    assert list(found) == [f"precip_{t:%Y%m%d%H}.tif" for t in ends]
    assert found.pop(name) == pytest.approx(rate, rel=1e-6)
    assert set(found.values()) == {0.0}


def test_the_evapotranspiration_of_a_step_is_the_mean_rate(tmp_path):
    case, _ = forced(tmp_path, wind_height_m=10)
    hourly = ready(case).forcing.values[NAME][:, 0]
    write_forcing(case, period(8, step=3 * HOUR), tmp_path / "ef5")
    found = written(tmp_path / "ef5", "pet")
    assert list(found)[0] == "pet_2016060103.tif"
    assert list(found.values()) == pytest.approx(
        hourly.reshape(8, 3).mean(axis=1), rel=1e-6)


@pytest.mark.parametrize("start, minutes, said", [
    (START, 60, ("1h", "YYYYMMDDHH")), (START, 180, ("3h", "YYYYMMDDHH")),
    (START, 1440, ("24h", "YYYYMMDDHH")),
    (START, 15, ("15u", "YYYYMMDDHHUU")),
    (START, 90, ("90u", "YYYYMMDDHHUU")),
    # hours that do not end on the hour
    (START + timedelta(minutes=30), 60, ("60u", "YYYYMMDDHHUU"))])
def test_a_step_in_the_words_of_ef5(start, minutes, said):
    assert frequency(period(1, start, timedelta(minutes=minutes))) == said


def test_steps_of_minutes(tmp_path):
    half = timedelta(minutes=30)
    values = weather(48, step=half, precipitation=np.arange(48) / 10)
    case, _ = forced(tmp_path, values, period(48, step=half),
                     table_=dict(step=half), wind_height_m=10)
    write_forcing(ready(case), period(48, step=half), tmp_path / "ef5")
    found = written(tmp_path / "ef5", "precip")
    assert list(found)[:2] == ["precip_201606010030.tif",
                               "precip_201606010100.tif"]
    # mm in half an hour are twice as many in an hour
    assert list(found.values()) == pytest.approx(np.arange(48) / 5, rel=1e-6)
    assert sum(found.values()) / 2 == pytest.approx(
        values["precipitation"].sum())
    assert mean_rain(case) == pytest.approx(
        values["precipitation"].sum() / 24)


def test_forcing_that_is_not_of_the_period(tmp_path):
    case = ready(forced(tmp_path, wind_height_m=10)[0])
    for when in (period(12), period(24, START + HOUR),
                 period(48, step=timedelta(minutes=30))):
        with pytest.raises(EF5Error, match="which are not the"):
            write_forcing(case, when, tmp_path / "ef5")
    assert not (tmp_path / "ef5").exists()


def test_a_case_that_lacks_something(tmp_path):
    with pytest.raises(EF5Error, match="no forcing"):
        write_forcing(small_case(), period(), tmp_path / "ef5")
    case, _ = forced(tmp_path)
    with pytest.raises(EF5Error, match="no reference evapotranspiration"):
        write_forcing(case, period(), tmp_path / "ef5")


# ----------------------------- the places ------------------------------
def stations(tmp_path, interpolation, *places, heights=None):
    """The small case with stations at (row, column) of its grid, where each
    has rain of 1, 2, 3 ... mm in every hour, and all the same temperature."""
    grid = small_case().grid
    entries = []
    for number, (row, col) in enumerate(places, start=1):
        x, y = grid.centres(row, col)
        table(tmp_path / f"s{number}.txt", weather(
            24, precipitation=np.full(24, float(number))))
        entries.append({**STATION, "name": f"s{number}", "x": float(x),
                        "y": float(y), "path": f"s{number}.txt"})
        if heights:
            entries[-1]["elevation_m"] = heights[number - 1]
    case = small_case()
    add_forcing(case, options(tmp_path, stations=entries, wind_height_m=10,
                              interpolation=interpolation), period())
    return ready(case)


def test_the_nearest_place(tmp_path):
    """The basin of the small case is the first three rows of its three
    columns. From (1, 1) both stations are 1 cell away: the first counts."""
    case = stations(tmp_path, "nearest", (1, 0), (1, 2), (30, 1))
    write_forcing(case, period(), tmp_path / "ef5")
    values = read(tmp_path / "ef5" / "precip" / "precip_2016060105.tif")
    assert values.tolist() == [[1, 1, 2], [1, 1, 2], [1, 1, 2],
                               [NODATA] * 3]


def test_the_inverse_square_of_the_distance(tmp_path):
    case = stations(tmp_path, "inverse_distance", (0, 0), (0, 2), (5, 1))
    write_forcing(case, period(), tmp_path / "ef5")
    values = read(tmp_path / "ef5" / "precip" / "precip_2016060105.tif")
    # a station in the middle of a cell is alone there
    assert (values[0, 0], values[0, 2]) == (1, 2)
    # (0, 1): 1 cell from both, and 5 from the third
    assert values[0, 1] == pytest.approx((1 + 2 + 3 / 25) / (2 + 1 / 25))
    # (2, 1): the squares are 5, 5 and 9
    assert values[2, 1] == pytest.approx(
        (1 / 5 + 2 / 5 + 3 / 9) / (2 / 5 + 1 / 9))


def test_a_grid_of_weather_gives_every_cell_its_own(tmp_path):
    """Four cells of the weather meet in the basin; the one in the
    north-west gets more rain."""
    grid = small_case().grid
    x, y = grid.west + 1.4 * grid.dx, grid.north - 1.6 * grid.dy
    case, _ = gridded(tmp_path, west=x - 2500, north=y + 2500,
                      more={"wind_height_m": 10},
                      values=weather(24, precipitation=np.full(24, 3.0)))
    rain = case.forcing.values["precipitation"].copy()
    rain[:, 0, 0] = 9
    case.forcing = replace(case.forcing, values={
        **case.forcing.values, "precipitation": rain})
    write_forcing(ready(case), period(), tmp_path / "ef5")
    values = read(tmp_path / "ef5" / "precip" / "precip_2016060200.tif")
    # the border runs 1.4 cells from the west and 1.6 from the north, so the
    # middle of the second column and that of the second row lie beyond it
    assert values.tolist() == [[9, 3, 3], [9, 3, 3], [3, 3, 3],
                               [NODATA] * 3]


def test_many_places_and_cells_go_through_in_blocks(tmp_path, monkeypatch):
    case = stations(tmp_path, "inverse_distance", (0, 0), (4, 2), (5, 1))
    whole = on_the_basin(case, case.forcing.values["precipitation"])
    monkeypatch.setattr("casewright.ef5.forcing.BLOCK", 7)
    write_forcing(case, period(), tmp_path / "ef5")
    values = read(tmp_path / "ef5" / "precip" / "precip_2016060105.tif")
    assert values[:3].ravel() == pytest.approx(whole[4], rel=1e-6)
    assert whole.shape == (24, 9)


def test_steps_of_several_hours_go_through_in_blocks(tmp_path, monkeypatch):
    rain = np.arange(24.0)
    case, _ = forced(tmp_path, weather(24, precipitation=rain),
                     wind_height_m=10)
    # the nine cells of the basin in two steps, 18 numbers
    monkeypatch.setattr("casewright.ef5.forcing.BLOCK", 20)
    write_forcing(ready(case), period(8, step=3 * HOUR), tmp_path / "ef5")
    assert list(written(tmp_path / "ef5", "precip").values()) == \
        pytest.approx(rain.reshape(8, 3).mean(axis=1), rel=1e-6)


# --------------------------- the temperature ---------------------------
def temperature(folder):
    """That of every step in every cell of the basin, as (step, cell)."""
    inside = small_case().fields["basin_mask"].values == 1
    grids = [read(path) for path in sorted((folder / "temp").iterdir())]
    assert all((values[~inside] == NODATA).all() for values in grids)
    return np.array([values[inside] for values in grids])


def height():
    """Of the cells of the basin, m."""
    fields = small_case().fields
    return fields["elevation"].values[
        fields["basin_mask"].values == 1].astype("float64")


@pytest.mark.parametrize("hours", [1, 3, 24])
def test_the_temperature_is_the_mean_at_the_height_of_the_cell(hours,
                                                               tmp_path):
    case, _ = forced(tmp_path, wind_height_m=10)
    when = period(24 // hours, step=hours * HOUR)
    write_forcing(ready(case), when, tmp_path / "ef5", LAPSE)
    names = sorted(p.name for p in (tmp_path / "ef5" / "temp").iterdir())
    assert names == [f"temp_{START + (i + 1) * when.timestep:%Y%m%d%H}.tif"
                     for i in range(when.steps)]
    mean = case.forcing.values["air_temperature"][:, 0].astype(
        "float64").reshape(-1, hours).mean(axis=1)
    # the station lies at 731.5 m, and each cell 70 to 170 m above it
    assert temperature(tmp_path / "ef5") == pytest.approx(
        mean[:, None] + LAPSE * (height() - 731.5), abs=2e-6)


def test_a_run_without_snow_gets_no_temperature(tmp_path):
    case, _ = forced(tmp_path, wind_height_m=10)
    assert write_forcing(ready(case), period(), tmp_path / "ef5") is None
    assert sorted(p.name for p in (tmp_path / "ef5").iterdir()) == [
        "pet", "precip"]


def test_without_a_lapse_rate_a_cell_has_the_temperature_of_its_place(
        tmp_path):
    case, _ = forced(tmp_path, wind_height_m=10)
    write_forcing(ready(case), period(), tmp_path / "ef5", 0.0)
    assert (temperature(tmp_path / "ef5") == case.forcing.values[
        "air_temperature"]).all()


def test_each_station_has_a_height_of_its_own(tmp_path):
    """Two stations with the same temperature, at 500 and at 1500 m."""
    places = dict(heights=(500, 1500))
    case = stations(tmp_path, "nearest", (0, 0), (0, 2), **places)
    write_forcing(case, period(), tmp_path / "near", LAPSE)
    there = case.forcing.values["air_temperature"][:, :1].astype("float64")
    # the middle column is as far from both, and takes the first
    low = np.array([500, 500, 1500] * 3)
    assert temperature(tmp_path / "near") == pytest.approx(
        there + LAPSE * (height() - low), abs=2e-6)
    case = stations(tmp_path, "inverse_distance", (0, 0), (0, 2), **places)
    write_forcing(case, period(), tmp_path / "all", LAPSE)
    found = temperature(tmp_path / "all")
    # the middle column: half of each. The corners: a station alone
    low = np.array([500, 1000, 1500])
    assert found[:, :3] == pytest.approx(
        there + LAPSE * (height()[:3] - low), abs=2e-6)
    # the cell under the first station: 1 and 5 are the squares
    assert found[:, 3] == pytest.approx(there[:, 0] + LAPSE * (
        height()[3] - (500 * 5 + 1500) / 6), abs=2e-6)


def test_each_cell_of_a_grid_has_a_height_of_its_own(tmp_path):
    """As in the test with a grid of rain: the first column of the basin and
    its first two rows lie in the north-west cell of the weather."""
    grid = small_case().grid
    x, y = grid.west + 1.4 * grid.dx, grid.north - 1.6 * grid.dy
    case, _ = gridded(tmp_path, west=x - 2500, north=y + 2500,
                      more={"wind_height_m": 10})
    ground = np.array([[600, 1200], [300, 2000]], dtype="float32")
    case.forcing = replace(case.forcing, elevation=ground)
    write_forcing(ready(case), period(), tmp_path / "ef5", LAPSE)
    there = case.forcing.values["air_temperature"][:, 0, 0].astype("float64")
    low = np.array([600, 1200, 1200, 600, 1200, 1200, 300, 2000, 2000])
    assert temperature(tmp_path / "ef5") == pytest.approx(
        there[:, None] + LAPSE * (height() - low), abs=2e-6)


@pytest.mark.parametrize("block", [1, 40, 70])
def test_the_temperature_goes_through_in_blocks(block, tmp_path,
                                                monkeypatch):
    values = weather(24, precipitation=np.arange(24.0),
                     air_temperature=np.linspace(-6, 9, 24))
    case, _ = forced(tmp_path, values, wind_height_m=10)
    when = period(8, step=3 * HOUR)
    share = write_forcing(ready(case), when, tmp_path / "whole", LAPSE)
    # in the first twelve hours it snows in every cell, in the last nowhere
    assert 0.2 < share < 0.4
    # nine cells and three kinds: 27 numbers for each step
    monkeypatch.setattr("casewright.ef5.forcing.BLOCK", block)
    assert write_forcing(case, when, tmp_path / "parts",
                         LAPSE) == pytest.approx(share)
    for path in (tmp_path / "whole").rglob("*.tif"):
        assert path.read_bytes() == (
            tmp_path / "parts" / path.relative_to(tmp_path / "whole")
            ).read_bytes()


def test_the_share_that_ef5_takes_for_snow(tmp_path):
    """It snows below 1 degC and rains at 1 degC, by the temperature of the
    cell in the step."""
    values = rainy(h3=6.0, h12=2.0, h20=2.0)
    values["air_temperature"] = np.select(
        [np.arange(24) < 6, np.arange(24) < 13], [0.6, 1.0], 5.0)
    case, _ = forced(tmp_path, values, wind_height_m=10)

    def share(name, lapse, hours=1):
        return write_forcing(ready(case), period(
            24 // hours, step=hours * HOUR), tmp_path / name, lapse)
    assert share("flat", 0.0) == pytest.approx(0.6)
    # colder than 1 degC by less than the last digit of EF5's numbers
    assert share("close", -1e-10) == pytest.approx(0.6)
    # 0.4 degC colder and more in the cells of the basin
    assert share("steep", LAPSE) == pytest.approx(0.8)
    assert share("warm", 0.0065) == 0
    # from 12:00 to 15:00 it has 3.7 degC in the mean
    assert share("slow", LAPSE, hours=3) == pytest.approx(0.6)
    dry, _ = forced(tmp_path, weather(24), wind_height_m=10)
    assert write_forcing(ready(dry), period(), tmp_path / "dry", LAPSE) == 0


# ----------------------------- the files -------------------------------
def test_the_files_are_what_ef5_reads(tmp_path):
    """Float32, one band, in strips, at the place of the DEM; EF5 takes any
    other for zeros or for a grid that lies elsewhere."""
    case, _ = forced(tmp_path, wind_height_m=10)
    write_forcing(ready(case), period(), tmp_path / "ef5", LAPSE)
    for kind in ("precip", "pet", "temp"):
        paths = list((tmp_path / "ef5" / kind).iterdir())
        assert len(paths) == 24
        with rasterio.open(paths[0]) as src:
            assert (src.count, src.dtypes[0], src.nodata) == (
                1, "float32", NODATA)
            assert src.shape == case.grid.shape
            assert src.crs == case.grid.crs
            assert src.transform.almost_equals(case.grid.transform, 1e-9)
        tags = tiff_tags(paths[0])
        assert TILE_WIDTH not in tags
        assert (tags[PLANAR_CONFIGURATION], tags[COMPRESSION]) == (1, 8)


@pytest.mark.parametrize("shape", [(16, 16), (20, 30), (300, 300)])
@pytest.mark.parametrize("kind", [{}, {"BIGTIFF": "YES"},
                                  {"ENDIANNESS": "BIG"}])
@pytest.mark.parametrize("form, tags", [
    ({}, {COMPRESSION: 1, PLANAR_CONFIGURATION: 1}),
    (dict(tiled=True, blockxsize=16, blockysize=16),
     {TILE_WIDTH: 16, PLANAR_CONFIGURATION: 1}),
    (dict(interleave="band"), {PLANAR_CONFIGURATION: 2}),
    (dict(compress="lzw"), {COMPRESSION: 5})])
def test_the_tags_of_a_tiff_file(shape, kind, form, tags, tmp_path):
    """In the classic form and as BigTIFF, in both orders of the bytes. For a
    raster of 16 by 16 cells GDAL tells the same of a tile and a strip, and
    for one band the same of both PlanarConfigurations."""
    with rasterio.open(
            tmp_path / "a.tif", "w", driver="GTiff", dtype="float32",
            count=1, height=shape[0], width=shape[1],
            transform=rasterio.transform.from_origin(0, 9, 1, 1),
            **form, **kind) as dst:
        dst.write(np.ones(shape, "float32"), 1)
    found = tiff_tags(tmp_path / "a.tif")
    assert (TILE_WIDTH in found) == ("tiled" in form)
    assert {tag: found[tag] for tag in tags} == tags


def test_the_share_that_falls_in_the_cold(tmp_path):
    """Rain and snow are not told apart in a case. The share of the
    precipitation that falls at 1 degC or below says what a run without snow
    leaves out."""
    values = rainy(h3=6.0, h12=2.0, h20=2.0)
    values["air_temperature"] = np.where(np.arange(24) < 13, 1.0, 5.0)
    case, _ = forced(tmp_path, values)
    assert cold_share(case, 1.0) == pytest.approx(0.8)
    assert cold_share(case, 0.9) == 0
    dry, _ = forced(tmp_path, weather(24))
    assert cold_share(dry, 1.0) == 0


def test_the_time_of_a_file_is_utc(tmp_path):
    """A period that is given on another clock."""
    start = datetime(2016, 6, 1, 5, tzinfo=UTC)
    case, _ = forced(tmp_path, weather(24, start), period(24, start),
                     table_=dict(start=start), wind_height_m=10)
    local = start.astimezone(timezone(timedelta(hours=-5)))
    write_forcing(ready(case), period(24, local), tmp_path / "ef5")
    names = sorted(p.name for p in (tmp_path / "ef5" / "pet").iterdir())
    assert names[0] == "pet_2016060106.tif"
