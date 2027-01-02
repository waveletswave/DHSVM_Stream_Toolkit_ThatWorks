"""Forcing: tables of stations, grids, the clock, gaps, DHSVM's files."""

import json
from dataclasses import replace
from datetime import datetime, timedelta, timezone

import netCDF4
import numpy as np
import pytest
import yaml
from rasterio.crs import CRS
from rasterio.warp import transform
from test_config import GOOD, changed, problems
from test_routing import configuration
from test_standard_case import case as small_case
from test_standard_case import same

from forktail.cli import main
from forktail.config import (ConfigError, Period, load_config, parse_config,
                             template_text)
from forktail.dhsvm.forcing import (MAX_STATIONS, ForcingFileError,
                                    station_entries, write_station_files)
from forktail.dhsvm.forcing import notes as forcing_notes
from forktail.forcing import (LIKELY, ForcingError, above_the_sky,
                              add_forcing, fill_shortwave, needed_cells,
                              read_table)
from forktail.standard_case import (FORCING_VALUES, CaseError, read_case,
                                    write_case)
from forktail.sun import sky_radiation

UTC = timezone.utc
HOUR = timedelta(hours=1)
START = datetime(2016, 6, 1, tzinfo=UTC)
# The place of the small case of the tests, in UTM zone 17 north.
X, Y = 266633.0, 3896366.0
LON, LAT = -83.5626, 35.1831
NAMES = tuple(FORCING_VALUES)
COLUMNS = [{"time": "%m/%d/%Y-%H:%M"}, {"air_temperature": "degC"},
           {"wind_speed": "m s-1"}, {"relative_humidity": "%"},
           {"shortwave": "W m-2"}, {"longwave": "W m-2"},
           {"precipitation": "m"}]
STATION = {"name": "valley", "x": X, "y": Y, "elevation_m": 731.5,
           "path": "valley.txt"}
FORCING = {"form": "stations", "utc_offset_hours": -5, "stamp": "end",
           "stations": [STATION], "columns": COLUMNS}
GRID = {"form": "grid", "utc_offset_hours": 0, "stamp": "end",
        "path": "met.nc", "elevation": "HGT", "variables": {
            "air_temperature": "T2", "wind_speed": "WS",
            "relative_humidity": "RH", "shortwave": "SW", "longwave": "LW",
            "precipitation": "P"}}
UNITS_IN_FILE = {"T2": "K", "WS": "m s-1", "RH": "%", "SW": "W m-2",
                 "LW": "W m-2", "P": "kg m-2"}


# ----------------------------- the sun ---------------------------------
def sun(moments, lat, lon):
    """The sine of the sun's height and the distance factor at moments given
    in UTC, by the formulas of NOAA's solar calculator (after Meeus), which
    are not those of sun.py."""
    moments = np.asarray(moments, "datetime64[s]")
    days = (moments - np.datetime64("2000-01-01T12", "s")) / np.timedelta64(
        86400, "s")
    t = days / 36525
    length = np.radians(280.46646 + t * (36000.76983 + 0.0003032 * t))
    anomaly = np.radians(357.52911 + t * (35999.05029 - 0.0001537 * t))
    flat = 0.016708634 - t * (0.000042037 + 0.0000001267 * t)
    center = np.radians(
        (1.914602 - t * (0.004817 + 0.000014 * t)) * np.sin(anomaly)
        + (0.019993 - 0.000101 * t) * np.sin(2 * anomaly)
        + 0.000289 * np.sin(3 * anomaly))
    node = np.radians(125.04 - 1934.136 * t)
    seen = length + center - np.radians(0.00569 + 0.00478 * np.sin(node))
    tilt = np.radians(23.4392911 - 0.0130042 * t + 0.00256 * np.cos(node))
    declination = np.arcsin(np.sin(tilt) * np.sin(seen))
    y = np.tan(tilt / 2) ** 2
    equation = (y * np.sin(2 * length) - 2 * flat * np.sin(anomaly)
                + 4 * flat * y * np.sin(anomaly) * np.cos(2 * length)
                - y ** 2 / 2 * np.sin(4 * length)
                - 1.25 * flat ** 2 * np.sin(2 * anomaly))
    distance = 1.000001018 * (1 - flat ** 2) / (
        1 + flat * np.cos(anomaly + center))
    hour = 2 * np.pi * (days % 1) + np.radians(lon) + equation
    phi = np.radians(lat)
    height = (np.sin(phi) * np.sin(declination)
              + np.cos(phi) * np.cos(declination) * np.cos(hour))
    return np.clip(height, 0, None), distance ** -2


def average(function, starts, step, parts=120):
    """The mean of ``function`` over intervals, by adding up."""
    offsets = ((np.arange(parts) + 0.5) / parts * step.total_seconds())
    starts = np.asarray(starts, "datetime64[s]")
    return np.mean([function(starts + np.timedelta64(int(v), "s"))
                    for v in offsets], axis=0)


def clear_sky(starts, step=HOUR, lat=LAT, lon=LON):
    """Shortwave under a clear sky: 0.7 of the beam for each air mass, and a
    tenth of it as diffuse light."""
    def at(moments):
        height, distance = sun(moments, lat, lon)
        mass = 1 / np.maximum(height, 0.01)
        return 1361 * distance * height * 0.7 ** mass * 1.1
    return average(at, starts, step)


# ----------------------------- the files -------------------------------
def hours(count, start=START, step=HOUR):
    first = np.datetime64(start.replace(tzinfo=None), "s")
    return first + np.arange(count) * np.timedelta64(
        int(step.total_seconds()), "s")


def weather(count, start=START, step=HOUR, **other):
    """A made-up series in the units of the standard case, by the start of
    each interval in UTC."""
    starts = hours(count, start, step)
    solar = (starts - starts.astype("datetime64[D]")) / np.timedelta64(
        3600, "s") + LON / 15 + step.total_seconds() / 7200
    values = {
        "air_temperature": np.round(
            12 + 8 * np.cos(2 * np.pi * (solar - 15) / 24), 4),
        "wind_speed": np.full(count, 2.25),
        "relative_humidity": np.round(
            70 - 20 * np.cos(2 * np.pi * (solar - 15) / 24), 4),
        "shortwave": np.round(clear_sky(starts, step), 4),
        "longwave": np.full(count, 310.5),
        "precipitation": np.zeros(count)}
    values.update(other)
    return values


def table(path, values, start=START, step=HOUR, clock=-5, stamp="end",
          time="%m/%d/%Y-%H:%M", drop=(), sep=" ", head=""):
    """Write a station table with precipitation in m, in the clock and with
    the stamps that the arguments say."""
    count = len(values["air_temperature"])
    moments = [start + timedelta(hours=clock) + (i + (stamp == "end")) * step
               for i in range(count)]
    lines = [sep.join([moments[i].strftime(time)] + [
        repr(float(values[name][i] / (
            1000 if name == "precipitation" else 1))) for name in NAMES])
        for i in range(count) if i not in drop]
    path.write_text(head + "\n".join(lines) + "\n")
    return path


def raster(path, values, west, north, dx, dy, shape=(2, 2), start=START,
           step=HOUR, stamp="end", crs="EPSG:32617", height=900.0,
           axes=("time", "y", "x"), units=UNITS_IN_FILE, no_data=(),
           far=False, **attributes):
    """Write a NetCDF file with the same series in every cell. ``west`` and
    ``north`` are the center of the first cell; ``no_data`` names cells that
    the file leaves empty."""
    count = len(values["air_temperature"])
    with netCDF4.Dataset(path, "w") as nc:
        size = dict(zip(axes, (count, *shape)))
        for name in axes:
            nc.createDimension(name, size[name])
        time = nc.createVariable(axes[0], "f8", (axes[0],))
        time.units = "hours since 2016-01-01 00:00:00"
        first = (start - datetime(2016, 1, 1, tzinfo=UTC)) / HOUR
        time[:] = first + (np.arange(count) + (stamp == "end")) * (
            step / HOUR)
        nc.createVariable(axes[1], "f8", (axes[1],))[:] = (
            north - dy * np.arange(shape[0]))
        nc.createVariable(axes[2], "f8", (axes[2],))[:] = (
            west + dx * np.arange(shape[1]))
        if crs:
            mapping = nc.createVariable("grid_mapping", "i4")
            mapping.crs_wkt = CRS.from_user_input(crs).to_wkt()
        for name, key in GRID["variables"].items():
            var = nc.createVariable(key, "f8", axes, fill_value=-9999.0)
            if units.get(key):
                var.units = units[key]
            if crs:
                var.grid_mapping = "grid_mapping"
            series = np.asarray(values[name], "f8") + (
                273.15 if units.get(key) == "K" else 0)
            block = np.broadcast_to(series[:, None, None],
                                    (count, *shape)).copy()
            for row, col in no_data:
                block[:, row, col] = -9999.0
            var[:] = block
        ground = nc.createVariable("HGT", "f4", axes[1:],
                                   fill_value=-9999.0)
        ground.units = "m"
        block = np.full(shape, height, "f4")
        for row, col in no_data:
            block[row, col] = -9999.0
        ground[:] = block
        for name, attrs in attributes.items():
            nc[name].setncatts(attrs)
    return path


def period(count=24, start=START, step=HOUR):
    return Period(start, start + count * step, step)


def options(tmp_path, section=FORCING, **more):
    return parse_config(changed("forcing", {**section, **more}),
                        tmp_path).forcing


def forced(tmp_path, values=None, when=None, section=FORCING, table_=None,
           **more):
    """The small case with one station, and what add_forcing says."""
    values = weather(24) if values is None else values
    table(tmp_path / "valley.txt", values, **(table_ or {}))
    case = small_case()
    notes = add_forcing(case, options(tmp_path, section, **more),
                        when or period())
    return case, "\n".join(notes)


def gridded(tmp_path, when=None, most=None, more=None, **grid):
    """The small case with a grid of 2 by 2 cells of 5 km around it. The
    basin lies in the first cell, 1 km from its south edge and 500 m from its
    east edge."""
    place = dict(west=X - 2000, north=Y + 1500, dx=5000, dy=5000)
    raster(tmp_path / "met.nc", grid.pop("values", None) or weather(24),
           **{**place, **grid})
    case = small_case()
    notes = add_forcing(case, options(tmp_path, GRID, **(more or {})),
                        when or period(), most)
    return case, "\n".join(notes)


def refused(tmp_path, *said, by=forced, **more):
    with pytest.raises(ForcingError) as exc:
        by(tmp_path, **more)
    for text in said:
        assert text in str(exc.value)
    return str(exc.value)


# ----------------------------- a table ---------------------------------
def test_a_table_as_dhsvm_reads_it(tmp_path):
    """Stamps at the end of the hour, on a clock five hours behind UTC."""
    values = weather(24)
    case, said = forced(tmp_path, values)
    forcing = case.forcing
    assert (forcing.form, forcing.start, forcing.step) == (
        "stations", START, HOUR)
    for name in NAMES:
        assert forcing.values[name].shape == (24, 1)
        assert forcing.values[name].dtype == FORCING_VALUES[name].dtype
        assert forcing.values[name][:, 0] == pytest.approx(values[name],
                                                           abs=1e-4)
    points = forcing.points(case.grid.crs)
    assert points.names == ("valley",)
    assert (points.x[0], points.y[0], points.elevation[0]) == (X, Y, 731.5)
    assert case.problems() == []
    assert "1 station" in said
    assert "end of the interval" in said and "UTC-5" in said


@pytest.mark.parametrize("stamp, clock", [("start", -5), ("end", 0),
                                          ("start", 5.5)])
def test_the_same_weather_on_another_clock(stamp, clock, tmp_path):
    first, _ = forced(tmp_path)
    second, _ = forced(tmp_path, stamp=stamp, utc_offset_hours=clock,
                       table_=dict(stamp=stamp, clock=clock))
    for name in NAMES:
        assert (first.forcing.values[name]
                == second.forcing.values[name]).all()


def test_a_table_with_other_columns_and_units(tmp_path):
    """Commas, a head, a column that is not used, other units, and the time
    in two columns."""
    values = weather(24, precipitation=np.arange(24) / 10)
    lines = ["day,hour,gauge,T,RH,wind,rain,LW,SW"]
    for i in range(24):
        at = START + i * HOUR
        lines.append(",".join([
            at.strftime("%Y-%m-%d"), at.strftime("%H"), "ok", *(
                repr(float(v)) for v in (
                    values["air_temperature"][i] + 273.15,
                    values["relative_humidity"][i] / 100,
                    values["wind_speed"][i] * 3.6,
                    values["precipitation"][i] / 25.4,
                    values["longwave"][i] * 3600 / 1e6,
                    values["shortwave"][i] * 3600))]))
    (tmp_path / "valley.txt").write_text("\n".join(lines))
    case = small_case()
    add_forcing(case, options(
        tmp_path, utc_offset_hours=0, stamp="start", header_lines=1,
        columns=[{"time": "%Y-%m-%d"}, {"time": "%H"}, "skip",
                 {"air_temperature": "K"}, {"relative_humidity": "1"},
                 {"wind_speed": "km/h"}, {"precipitation": "in"},
                 {"longwave": "MJ/m2"}, {"shortwave": "J m**-2"}]), period())
    for name in NAMES:
        assert case.forcing.values[name][:, 0] == pytest.approx(
            values[name], abs=1e-4), name


@pytest.mark.parametrize("unit, factor", [
    ("mm h-1", 2), ("kg m-2 s-1", 7200), ("mm", 1), ("kg/m^2", 1),
    ("m", 1000), ("cm", 10)])
def test_rain_as_an_amount_and_as_a_rate(unit, factor, tmp_path):
    """The intervals are two hours long."""
    step = 2 * HOUR
    columns = [*COLUMNS[:-1], {"precipitation": unit}]
    values = weather(12, step=step)
    values["precipitation"] = np.full(12, 6.0 / factor * 1000)
    case, _ = forced(tmp_path, values, when=period(12, step=step),
                     columns=columns, table_=dict(step=step))
    assert case.forcing.values["precipitation"][:, 0] == pytest.approx(6.0)


@pytest.mark.parametrize("change, said", [
    (lambda lines: lines[:3] + [lines[3] + " 7"] + lines[4:],
     "line 4 has 8 fields, and columns names 7"),
    (lambda lines: lines[:3] + [lines[3].replace("2.25", "calm")]
     + lines[4:], "line 4: 'calm' is no number (wind_speed)"),
    (lambda lines: ["date T W"] + lines, "line 1 has 3 fields"),
    (lambda lines: lines[:2] + [lines[2].replace("05/31", "2016-05-31")]
     + lines[3:], "line 3: '2016-05-31/2016-"),
    (lambda lines: lines[:5] + [lines[4]] + lines[5:],
     "the time stamps do not rise"),
    (lambda lines: lines[:5] + [lines[5].replace(":00", ":20", 1)]
     + lines[6:], "is mostly 60 minutes"),
    (lambda lines: lines[:1], "holds 1 record"),
    (lambda lines: [], "holds no record"),
    (lambda lines: ["# a remark"], "holds no record"),
])
def test_tables_that_cannot_be_read(change, said, tmp_path):
    path = table(tmp_path / "valley.txt", weather(24))
    path.write_text("\n".join(change(path.read_text().splitlines())))
    with pytest.raises(ForcingError) as exc:
        add_forcing(small_case(), options(tmp_path), period())
    assert said in str(exc.value) and "valley.txt" in str(exc.value)


def test_a_table_of_a_logger(tmp_path):
    """Four lines of head, fields in quotes, NAN for a missing value."""
    values = weather(24)
    lines = ['"TOA5","valley","CR1000","1","std","prog","2","hour"',
             '"TIMESTAMP","RECORD","T","U","RH","SW","LW","P"',
             '"TS","RN","C","m/s","%","W/m2","W/m2","mm"',
             '"","","Avg","Avg","Avg","Avg","Avg","Tot"']
    for i in range(24):
        at = START + (i - 4) * HOUR
        lines.append(",".join([f'"{at:%Y-%m-%d %H:%M:%S}"', str(i)] + [
            '"NAN"' if (name, i) == ("longwave", 5)
            else repr(float(values[name][i])) for name in NAMES]))
    (tmp_path / "valley.txt").write_text("\n".join(lines))
    case = small_case()
    add_forcing(case, options(tmp_path, header_lines=4, fill_gaps_up_to=1,
                              columns=[{"time": "%Y-%m-%d %H:%M:%S"}, "skip",
                                       {"air_temperature": "C"},
                                       {"wind_speed": "m/s"},
                                       {"relative_humidity": "%"},
                                       {"shortwave": "W/m2"},
                                       {"longwave": "W/m^2"},
                                       {"precipitation": "mm"}]), period())
    for name in NAMES:
        assert case.forcing.values[name][:, 0] == pytest.approx(
            values[name], abs=1e-4), name
    assert case.forcing.record["filled"] == {"valley": {"longwave": 1}}


def test_a_remark_and_an_empty_line_are_passed_over(tmp_path):
    path = table(tmp_path / "valley.txt", weather(24), head="# CS\n\n")
    stamps, values = read_table(path, options(tmp_path).columns)
    assert len(stamps) == 24 and set(values) == set(NAMES)


# ----------------------------- the period ------------------------------
def test_the_period_is_cut_out_of_a_longer_series(tmp_path):
    values = weather(96, START - 24 * HOUR)
    case, _ = forced(tmp_path, values, table_=dict(start=START - 24 * HOUR))
    assert case.forcing.start == START
    for name in NAMES:
        assert case.forcing.values[name][:, 0] == pytest.approx(
            values[name][24:48], abs=1e-4)


@pytest.mark.parametrize("when, said", [
    (period(24, START - HOUR), "begins at 2016-06-01 00:00 UTC, after the "
     "period does, at 2016-05-31 23:00"),
    (period(25), "ends at 2016-06-02 00:00 UTC, before the period does, at "
     "2016-06-02 01:00"),
    (period(48, START, HOUR / 2), "60 minutes, longer than the time step of "
     "the period, 30"),
    (period(16, START, 1.5 * HOUR), "the time step of the period, 90 "
     "minutes, is not a whole number"),
    (period(12, START + HOUR / 2, HOUR), "no interval of the forcing begins "
     "at 2016-06-01 00:30"),
])
def test_a_period_that_the_series_does_not_serve(when, said, tmp_path):
    refused(tmp_path, said, when=when)


# ----------------------------- bad values ------------------------------
@pytest.mark.parametrize("name", NAMES)
def test_a_code_for_a_missing_value_stops(name, tmp_path):
    values = weather(24)
    code = -999000.0 if name == "precipitation" else -999.0
    values[name] = values[name].copy()
    values[name][[5, 6, 9]] = code
    refused(tmp_path, f"valley: {name}: 3 records", "2016-06-01 05:00 UTC",
            "fill_gaps_up_to", values=values)


def test_a_missing_step_stops(tmp_path):
    said = refused(tmp_path, "2 records", "2016-06-01 07:00 UTC",
                   table_=dict(drop=(7, 8)))
    assert all(f"valley: {name}" in said for name in NAMES)


def test_text_for_a_missing_value_is_one(tmp_path):
    path = table(tmp_path / "valley.txt", weather(24))
    lines = path.read_text().splitlines()
    lines[4] = lines[4].replace("2.25", "NaN")
    path.write_text("\n".join(lines))
    with pytest.raises(ForcingError, match="valley: wind_speed: 1 record"):
        add_forcing(small_case(), options(tmp_path), period())


def test_short_gaps_are_filled_on_request_and_counted(tmp_path):
    values = weather(24)
    values["longwave"] = np.linspace(300, 323, 24)
    broken = {k: v.copy() for k, v in values.items()}
    broken["longwave"][[3, 4, 10]] = [-999, np.nan, 5000]
    case, said = forced(tmp_path, broken, fill_gaps_up_to=2,
                        table_=dict(drop=(20,)))
    assert case.forcing.values["longwave"][:, 0] == pytest.approx(
        values["longwave"], abs=1e-3)
    assert "longwave 4" in said and "wind_speed 1" in said
    assert case.forcing.record["filled"]["valley"] == {
        name: 4 if name == "longwave" else 1 for name in NAMES}


def test_a_gap_that_is_longer_or_open_is_not_filled(tmp_path):
    values = weather(24)
    values["longwave"] = np.full(24, 300.0)
    values["longwave"][[3, 4, 5]] = -999
    refused(tmp_path, "longwave: 3 records", "of 3 records", values=values,
            fill_gaps_up_to=2)
    values["longwave"] = np.full(24, 300.0)
    values["longwave"][[0, 23]] = -999      # nothing on the other side
    refused(tmp_path, "longwave: 2 records", values=values,
            fill_gaps_up_to=2)
    # with a record on each side of the period there is
    longer = weather(26, START - HOUR)
    longer["longwave"] = np.linspace(300, 325, 26)
    longer["longwave"][[1, 24]] = -999
    case, _ = forced(tmp_path, longer, fill_gaps_up_to=1,
                     table_=dict(start=START - HOUR))
    assert case.forcing.values["longwave"][:, 0] == pytest.approx(
        np.linspace(301, 324, 24), abs=1e-3)


def through(share, starts):
    """The shortwave of hours in which this share of it comes through."""
    return 1361 * share * average(
        lambda at: np.prod(sun(at, LAT, LON), axis=0), starts, HOUR)


def test_the_shortwave_in_a_gap_follows_the_sun(tmp_path):
    """A gap of a day and an hour, from the light of one afternoon to that of
    the next: a straight line between them would light the night."""
    values = weather(72, shortwave=through(0.6, hours(72)))
    broken = {name: numbers.copy() for name, numbers in values.items()}
    for numbers in broken.values():
        numbers[22:47] = -999
    case, said = forced(tmp_path, broken, period(72), fill_gaps_up_to=25)
    found = case.forcing.values["shortwave"][:, 0]
    assert found == pytest.approx(values["shortwave"], abs=1.0)
    night = values["shortwave"][22:47] == 0
    assert night.sum() == 9 and (found[22:47][night] == 0).all()
    assert "shortwave 25" in said
    assert "its share of what reaches the top of the atmosphere" in said


def test_the_share_that_comes_through_goes_in_a_straight_line():
    """From 0.2 before to 0.6 after a gap of three hours, and as it is on the
    one side of a gap that has daylight there alone."""
    starts = hours(24)
    share = np.where(np.arange(24) < 17, 0.2, 0.6)
    light = through(share, starts)[:, None]
    gaps = np.isin(np.arange(24), (16, 17, 18))[:, None]
    light[gaps] = np.nan
    fill_shortwave(light, gaps, starts, HOUR, [LAT], [LON])
    assert light[16:19, 0] == pytest.approx(
        through(np.array([0.3, 0.4, 0.5]), starts[16:19]), abs=1.0)
    gaps = (np.arange(24) < 16)[:, None]
    light[gaps] = np.nan
    fill_shortwave(light, gaps, starts, HOUR, [LAT], [LON])
    assert light[12:16, 0] == pytest.approx(
        through(0.3, starts[12:16]), abs=1.0)


def test_a_gap_with_all_the_daylight_there_is_stays_open():
    starts = hours(24)
    light = np.zeros((24, 1))
    gaps = (through(1, starts) > 0)[:, None]
    light[gaps] = np.nan
    fill_shortwave(light, gaps, starts, HOUR, [LAT], [LON])
    assert np.isnan(light[gaps]).all() and (light[~gaps] == 0).all()


def test_what_a_sensor_reads_just_outside_the_range(tmp_path):
    """A little light at night below 0, and air a little over saturation."""
    values = weather(24)
    night = values["shortwave"] == 0
    values["shortwave"] = np.where(night, -3.2, values["shortwave"])
    values["relative_humidity"] = values["relative_humidity"].copy()
    values["relative_humidity"][3] = 102.5
    case, said = forced(tmp_path, values)
    assert (case.forcing.values["shortwave"][night, 0] == 0).all()
    assert case.forcing.values["relative_humidity"][3, 0] == 100
    assert f"shortwave {night.sum()}" in said
    assert "relative_humidity 1" in said
    values["relative_humidity"][3] = 106
    refused(tmp_path, "relative_humidity: 1 record", values=values)
    values["relative_humidity"][3] = 90
    values["shortwave"][night] = -16
    refused(tmp_path, f"shortwave: {night.sum()} records", values=values)


def test_two_stations(tmp_path):
    first, second = weather(24), weather(24, wind_speed=np.full(24, 7.0))
    table(tmp_path / "valley.txt", first)
    table(tmp_path / "ridge.txt", second)
    ridge = {"name": "ridge", "x": X + 500, "y": Y, "elevation_m": 1400,
             "path": "ridge.txt"}
    case = small_case()
    said = "\n".join(add_forcing(case, options(
        tmp_path, stations=[STATION, ridge]), period()))
    assert case.forcing.points(case.grid.crs).names == ("valley", "ridge")
    assert case.forcing.values["wind_speed"][0].tolist() == [2.25, 7.0]
    assert case.forcing.interpolation == "inverse_distance"
    assert "2 stations" in said
    assert {"forcing_valley", "forcing_ridge"} <= set(case.sources)
    # the second is outside the grid of the case, the first inside it: the
    # DEM there is 800 to 900 m, and the user's elevation stays
    assert "valley: 731.5 m" in said and "ridge" not in said.partition(
        "elevation")[2]
    assert case.forcing.points(case.grid.crs).elevation.tolist() == [
        731.5, 1400]


def test_an_elevation_near_the_dem_is_not_reported(tmp_path):
    _, said = forced(tmp_path, stations=[{**STATION, "elevation_m": 850}])
    assert "the DEM" not in said


def test_stations_need_one_step(tmp_path):
    table(tmp_path / "ridge.txt", weather(8, step=3 * HOUR), step=3 * HOUR)
    ridge = {**STATION, "name": "ridge", "path": "ridge.txt"}
    refused(tmp_path, "ridge.txt: its intervals have 180 minutes and those "
            "of valley.txt 60", stations=[STATION, ridge],
            when=period(8, step=3 * HOUR))


def test_a_station_in_a_wrong_place(tmp_path):
    """100 km off, and with x and y in each other's place."""
    _, said = forced(tmp_path, stations=[{**STATION, "x": X + 100e3}])
    assert "valley lies 100 km from the grid" in said
    _, said = forced(tmp_path, stations=[{**STATION, "x": X + 40e3}])
    assert "from the grid" not in said
    refused(tmp_path, "the clock", "at 2.10 N, 51.81 W",
            stations=[{**STATION, "x": Y, "y": X}])
    refused(tmp_path, "station valley lies nowhere on the earth",
            stations=[{**STATION, "x": 5e8}])


def test_more_stations_than_a_model_takes(tmp_path):
    values = weather(24)
    table(tmp_path / "valley.txt", values)
    many = [{**STATION, "name": f"s{i}"} for i in range(4)]
    with pytest.raises(ForcingError, match="4 stations, and 3 is the most"):
        add_forcing(small_case(), options(tmp_path, stations=many), period(),
                    3)
    add_forcing(small_case(), options(tmp_path, stations=many), period(), 4)


# ----------------------------- the clock -------------------------------
@pytest.mark.parametrize("lat, day, height", [
    (0.0, "2016-03-20T04:30", 1 / np.pi),       # a day between the seasons
    (90.0, "2016-06-20T22:34", np.sin(np.radians(23.4365)))])
def test_radiation_at_the_equator_and_at_the_pole(lat, day, height):
    """The mean of the sine of the sun's height over a day is 1/pi at the
    equator at an equinox, and that of the tilt of the earth at the pole at
    a solstice. The day here is the one around the moment of each."""
    start = np.datetime64(day, "s") - np.timedelta64(43200, "s")
    ours = sky_radiation([start], timedelta(days=1), [lat], [0.0])
    distance = {0.0: 0.99607, 90.0: 1.01624}[lat]
    assert ours == pytest.approx(1361 * height / distance ** 2, rel=5e-4)


def test_radiation_of_a_moment():
    """The place of the sun on 13 October 1992 at 0 h, example 25.a of
    Meeus, Astronomical Algorithms: declination -7.78507 degrees, distance
    0.99766 au; equation of time (his example 28.a) +13 min 42.6 s."""
    lat, lon = 35.0, 160.0
    second = timedelta(seconds=2)
    start = np.datetime64("1992-10-12T23:59:59", "s")
    ours = sky_radiation([start], second, [lat], [lon])
    angle = np.radians(-180 + lon + (13 + 42.6 / 60) / 4)
    phi, tilt = np.radians([lat, -7.78507])
    height = np.sin(phi) * np.sin(tilt) + np.cos(phi) * np.cos(
        tilt) * np.cos(angle)
    assert ours == pytest.approx(1361 / 0.99766 ** 2 * height, rel=1e-4)


def test_radiation_of_a_day():
    """Example 8 of FAO Irrigation and Drainage Paper 56: 32.2 MJ m-2 at 20
    degrees south on 3 September, with a solar constant of 1366.7. FAO takes
    the declination from one sine wave, which is 0.6 degrees off that day;
    with the real one the day has 1% less."""
    day = np.array(["2015-09-03"], "datetime64[s]")
    ours = sky_radiation(day, timedelta(days=1), [-20.0], [0.0])
    assert ours.shape == (1, 1)
    assert ours[0, 0] * 86400 / 1e6 * 1366.7 / 1361 == pytest.approx(
        32.2, rel=0.015)
    # in the polar night there is none, and on the polar day no evening
    assert sky_radiation(day - np.timedelta64(80, "D"), HOUR, [-80.0],
                         [0.0]) == 0
    noon_and_midnight = np.array(["2016-06-21T12", "2016-06-21T00"],
                                 "datetime64[s]")
    assert (sky_radiation(noon_and_midnight, HOUR, [80.0], [0.0])
            > 200).all()


@pytest.mark.parametrize("step", [HOUR / 4, HOUR, 3 * HOUR])
@pytest.mark.parametrize("lat, lon", [(35.2, -83.6), (-41.0, 174.0),
                                      (68.0, 20.0)])
def test_radiation_of_an_interval_is_its_mean(step, lat, lon):
    starts = hours(400, datetime(2016, 3, 1, tzinfo=UTC), step)
    ours = sky_radiation(starts, step, [lat, lat], [lon, lon])

    def added(moments):
        height, distance = sun(moments, lat, lon)
        return 1361 * distance * height
    assert ours[:, 0] == pytest.approx(average(added, starts, step), abs=0.5)
    assert (ours[:, 0] == ours[:, 1]).all()


@pytest.mark.parametrize("shift, clock, stops", [
    (0, -5, False), (1, -5, True), (-1, -5, True), (0, 0, True)])
def test_a_wrong_clock_stops(shift, clock, stops, tmp_path):
    """A year of clear days on the clock of Eastern Standard Time: read as
    it is, with the stamps an hour late and early, and with a clock of UTC
    declared for it."""
    count = 366 * 24
    start = datetime(2016, 1, 1, tzinfo=UTC)
    values = weather(count + 48, start - 24 * HOUR)
    values["shortwave"] = np.roll(values["shortwave"], shift)
    table_ = dict(start=start - 24 * HOUR)
    when = period(count, start)
    if stops:
        said = refused(tmp_path, "top of the atmosphere", "utc_offset_hours",
                       "stamp", values=values, when=when, table_=table_,
                       utc_offset_hours=clock)
        assert "on_clock_problem" in said
        case, said = forced(tmp_path, values, when=when, table_=table_,
                            utc_offset_hours=clock,
                            on_clock_problem="report")
        assert "clock" in said and "allowed" in said
        # the shift that puts it right is named
        hours = {(1, -5): "1 h earlier", (-1, -5): "1 h later",
                 (0, 0): "5 h later"}[shift, clock]
        assert f"with every interval {hours} it would be 0.0%" in said
        assert case.forcing.record["above_the_sky"]["valley"] == (
            pytest.approx(0.095 if clock else 0.63, abs=0.005))
    else:
        case, said = forced(tmp_path, values, when=when, table_=table_)
        assert case.forcing.record["above_the_sky"]["valley"] == 0
        assert "warmest at 15" in said


@pytest.mark.parametrize("stamp, words", [
    # three hours late
    ("start", ("the clock of the forcing looks wrong",
               "with every interval 3 h earlier it would be")),
    # read as what they are; no clock helps, for their sun itself is late
    ("end", ("does not fit the sun", "no other shift by whole hours",
             "unit"))])
def test_a_series_with_a_sun_of_its_own_stops(stamp, words, tmp_path):
    """Means of three hours that end at their stamps, made from daily values
    with one share of the sky's radiation for the whole day and a sun that is
    17 minutes late, as those of PNNL's Chiwawa example."""
    start = datetime(2016, 1, 1, tzinfo=UTC)
    step, count = 3 * HOUR, 366 * 8
    made = weather(count + 16, start - 24 * HOUR, step)

    def light(moments):
        height, distance = sun(moments - np.timedelta64(17, "m"), LAT, LON)
        return 0.75 * 1361 * distance * height
    made["shortwave"] = np.round(average(
        light, hours(count + 16, start - 24 * HOUR, step), step), 4)
    said = refused(
        tmp_path, "top of the atmosphere", *words, values=made,
        when=period(count, start, step), stamp=stamp,
        table_=dict(start=start - 24 * HOUR, step=step, stamp="end"))
    assert ("no other shift" in said) == (stamp == "end")


def test_twilight_is_no_wrong_clock():
    """A sensor reads a few W/m2 before the sun is up."""
    starts = hours(24 * 90)
    light = clear_sky(starts)
    light = np.where(light < 6, 6.0, light)[:, None]
    assert above_the_sky(starts, HOUR, light, [LAT], [LON]) == [0]
    # no light at all, as in a night: there is nothing to judge
    assert above_the_sky(starts, HOUR, 0 * light, [LAT], [LON]) == [0]


# ------------------------ means over the period ------------------------
def test_the_build_tells_the_mean_of_every_variable(tmp_path):
    values = weather(48, precipitation=np.full(48, 0.5))
    case, said = forced(tmp_path, values, when=period(48))
    sky = sky_radiation(hours(48), HOUR, [LAT], [LON]).mean()
    light = values["shortwave"].mean()
    assert ("\nforcing: means over the period, 2 days\n"
            "  air temperature: 12 degC\n"
            "  wind speed: 2.25 m s-1\n"
            "  relative humidity: 70 %\n"
            f"  shortwave: {light:.0f} W m-2, {100 * light / sky:.3g} % of "
            "what reaches the top of the atmosphere\n"
            "  longwave: 310 W m-2\n"
            "  precipitation: 24 mm in all") in said
    assert "unlikely" not in said and "a year" not in said
    record = case.forcing.record
    assert list(record["over_the_period"]) == list(NAMES)
    assert record["over_the_period"]["wind_speed"] == [2.25, 2.25]
    assert record["over_the_period"]["precipitation"] == pytest.approx(
        [24, 24])
    assert record["unlikely"] == {}     # looked at, and nothing found


def test_the_means_of_several_stations_are_a_range(tmp_path):
    table(tmp_path / "valley.txt", weather(24))
    table(tmp_path / "ridge.txt", weather(
        24, relative_humidity=np.full(24, 0.7), wind_speed=np.zeros(24)))
    table(tmp_path / "pass.txt", weather(
        24, relative_humidity=np.full(24, 0.4)))
    case = small_case()
    said = "\n".join(add_forcing(case, options(tmp_path, stations=[
        {**STATION, "name": name, "path": f"{name}.txt"}
        for name in ("valley", "ridge", "pass")]), period()))
    assert "  relative humidity: 0.4 to 70 %\n" in said
    assert ("note: a mean relative humidity of 0.4 % at pass and 1 other "
            "place is unlikely, 5 to 100 is expected") in said
    assert "note: a mean wind speed of 0 m s-1 at ridge is unlikely" in said
    assert case.forcing.record["unlikely"] == {
        "relative_humidity": ["ridge", "pass"], "wind_speed": ["ridge"]}
    assert case.forcing.record["over_the_period"]["relative_humidity"] == (
        pytest.approx([0.4, 70]))


@pytest.mark.parametrize("name, unit, value, said", [
    # the three of the review of pull request 63
    ("shortwave", "J m-2", None, "shortwave of 0.0"),
    ("shortwave", None, 0, "shortwave of 0 % of what reaches the top of the "
     "atmosphere is unlikely, 5 to 90 is expected"),
    ("relative_humidity", None, 0.7, "a mean relative humidity of 0.7 % is "
     "unlikely, 5 to 100 is expected"),
    ("wind_speed", None, 0, "a mean wind speed of 0 m s-1 is unlikely, 0.1 "
     "to 20 is expected"),
    ("air_temperature", None, 45, "a mean air temperature of 45 degC is "
     "unlikely, -40 to 40 is expected"),
    ("longwave", None, 60, "a mean longwave of 60 W m-2 is unlikely, 100 to "
     "500 is expected")])
def test_a_wrong_unit_or_a_dead_sensor_is_told(name, unit, value, said,
                                               tmp_path):
    """Numbers that lie inside the range of their variable, one by one: in
    ``unit``, though the table holds W m-2, or ``value`` in every record."""
    columns = [{name: unit} if unit and name in column else column
               for column in COLUMNS]
    values = weather(24, **({} if unit else {name: np.full(24, value)}))
    case, told = forced(tmp_path, values, columns=columns)
    assert f"note: {said}" in told
    assert "Is it in another unit, or did the sensor fail?" in told
    assert told.count("unlikely") == 1
    assert case.forcing.record["unlikely"] == {name: ["valley"]}


@pytest.mark.parametrize("name", ["air_temperature", "wind_speed",
                                  "relative_humidity", "longwave"])
@pytest.mark.parametrize("side", [0, 1])
def test_a_mean_at_a_limit_is_likely(name, side, tmp_path):
    values = weather(24, **{name: np.full(24, LIKELY[name][side])})
    case, told = forced(tmp_path, values)
    assert "unlikely" not in told
    assert case.forcing.record["unlikely"] == {}


@pytest.mark.parametrize("rain, days, said", [
    # 10 mm a year and 50 mm a day, in a month or more
    (0, 30, "precipitation of 0 mm a year is unlikely, 10 to 18,250 is "
     "expected"),
    (0.0009, 31, "precipitation of 7.89 mm a year is unlikely"),
    (2.1, 30, "precipitation of 18,409 mm a year is unlikely"),
    (0.0012, 31, None), (2.0, 30, None),
    # less than a month says little of a year
    (0, 29, None), (3.0, 29, None)])
def test_an_unlikely_amount_of_rain(rain, days, said, tmp_path):
    values = weather(24 * days, precipitation=np.full(24 * days, rain))
    case, told = forced(tmp_path, values, when=period(24 * days))
    assert ("mm a year" in told) == (days >= 30)
    if rain == 2:
        assert ("\n  precipitation: 1,440 mm in all, 17,532 mm a year"
                in told)
    if said:
        assert f"note: {said}" in told
    else:
        assert "unlikely" not in told
    assert case.forcing.record["unlikely"] == (
        {"precipitation": ["valley"]} if said else {})


def test_a_winter_without_sun_is_likely(tmp_path):
    """Beyond the polar circle the radiation at the top of the atmosphere is
    0 too, and nothing can be said about the clock."""
    start = datetime(2016, 12, 10, tzinfo=UTC)
    case = small_case()
    case.grid = replace(case.grid, north=8.6e6)
    values = weather(24, start, shortwave=np.zeros(24))
    table(tmp_path / "valley.txt", values, start)
    said = "\n".join(add_forcing(case, options(tmp_path, stations=[
        {**STATION, "y": 8.6e6 - 50}]), period(24, start)))
    assert "unlikely" not in said
    assert "  shortwave: 0 W m-2\n" in said


def test_shortwave_that_is_never_there_is_no_proof_of_the_clock(tmp_path):
    """0% of no record at all read like a clock that was found right."""
    case, said = forced(tmp_path, weather(24, shortwave=np.zeros(24)))
    assert "above the top of the atmosphere" not in said
    assert ("forcing: no record has more than 10 W m-2 of shortwave, so the "
            "sun cannot show whether the clock is right") in said
    assert case.forcing.record["above_the_sky"] == {"valley": None}
    assert "warmest at 15" in said      # what the temperature says of it


# ----------------------------- a grid ----------------------------------
def test_a_basin_inside_one_cell_of_a_coarse_grid(tmp_path):
    """No cell center lies in the basin."""
    case, said = gridded(tmp_path)
    forcing = case.forcing
    assert forcing.form == "grid" and forcing.interpolation == "nearest"
    assert forcing.needed.sum() == 1
    assert "1 cell" in said
    points = forcing.points(case.grid.crs)
    assert len(points.names) == 1
    assert (points.x[0], points.y[0]) == pytest.approx((X - 2000, Y + 1500))
    assert points.elevation[0] == 900
    values = weather(24)
    for name in NAMES:
        assert points.values[name].shape == (24, 1)
        assert points.values[name][:, 0] == pytest.approx(values[name],
                                                          abs=1e-3)
    assert case.problems() == []


def test_a_basin_where_four_cells_meet(tmp_path):
    grid = small_case().grid
    x, y = grid.west + 1.4 * grid.dx, grid.north - 1.6 * grid.dy
    case, said = gridded(tmp_path, west=x - 2500, north=y + 2500)
    assert case.forcing.needed.sum() == 4
    assert "4 cells" in said


def test_the_nearest_cell_of_each_basin_cell():
    rng = np.random.default_rng(3)
    basin = rng.uniform(0, 100, (500, 2))
    cells = rng.uniform(-20, 120, (300, 2))
    has = rng.random(300) < 0.7
    nearest, distance = needed_cells(basin, cells, has)
    for i in range(500):
        d = np.hypot(*(cells - basin[i]).T)
        d[~has] = np.inf
        assert nearest[i] == d.argmin()
        assert distance[i] == pytest.approx(d.min())


def test_too_many_cells_stop_before_a_series_is_read(tmp_path, monkeypatch):
    assert MAX_STATIONS == 1000
    monkeypatch.setattr("forktail.forcing.series_of", None)
    grid = small_case().grid
    place = dict(west=grid.west + grid.dx / 2, north=grid.north - grid.dy / 2,
                 dx=grid.dx, dy=grid.dy, shape=grid.shape)
    # nine cells of the small case lie in its basin
    refused(tmp_path, "needs 9 cells", "8", by=gridded, most=8, **place)


def test_a_grid_in_degrees(tmp_path):
    """South up, longitudes from 0 to 360, single precision."""
    case, said = gridded(tmp_path, crs="EPSG:4326", west=360 + LON - 0.02,
                         north=LAT - 0.04, dx=0.0625, dy=-0.0625,
                         axes=("time", "lat", "lon"), shape=(3, 4))
    assert case.forcing.needed.sum() == 1
    points = case.forcing.points(case.grid.crs)
    x, y = transform("EPSG:4326", case.grid.crs, [LON - 0.02],
                     [LAT - 0.04 + 0.0625])
    assert (points.x[0], points.y[0]) == pytest.approx((x[0], y[0]), abs=1)
    assert abs(points.x[0] - X) < 5000 and abs(points.y[0] - Y) < 5000


def test_a_grid_of_the_whole_earth(tmp_path):
    """Its far cells have no place in the coordinate system of the case. The
    cells near the basin have no data here, so all of them are looked at."""
    dry = [(row, col) for row in range(3, 8) for col in range(18, 28)]
    case, said = gridded(tmp_path, crs="EPSG:4326", west=0, north=80, dx=10,
                         dy=10, shape=(17, 36), no_data=dry,
                         more={"missing_in_basin": "nearest"})
    points = case.forcing.points(case.grid.crs)
    assert len(points.names) == 1
    lon, lat = transform(case.grid.crs, "EPSG:4326", points.x, points.y)
    assert (lon[0], lat[0]) == pytest.approx((-80, 40), abs=1e-6)


def test_the_crs_can_come_from_the_configuration(tmp_path):
    refused(tmp_path, "names no coordinate system", "forcing.crs",
            by=gridded, crs=None)
    case, _ = gridded(tmp_path, crs=None, more={"crs": "EPSG:32617"})
    assert case.forcing.crs.to_epsg() == 32617


def test_cells_without_data(tmp_path):
    """The basin lies in the first cell, and that has no data."""
    refused(tmp_path, "9 cells of the basin", "missing_in_basin",
            by=gridded, no_data=[(0, 0)])
    case, said = gridded(tmp_path, no_data=[(0, 0)],
                         more={"missing_in_basin": "nearest"})
    # the next one to the east is nearer than the one to the south
    points = case.forcing.points(case.grid.crs)
    assert (points.x, points.y) == (pytest.approx([X + 3000]),
                                    pytest.approx([Y + 1500]))
    assert "9 cells of the basin" in said and "up to 3.4 km away" in said


def test_a_grid_that_does_not_reach_the_basin(tmp_path):
    refused(tmp_path, "9 cells of the basin", by=gridded, west=X + 8000)
    case, _ = gridded(tmp_path, west=X + 8000,
                      more={"missing_in_basin": "nearest"})
    assert case.forcing.needed.sum() == 1


@pytest.mark.parametrize("change, said", [
    (dict(units={**UNITS_IN_FILE, "T2": ""}), "T2 has no units"),
    (dict(units={**UNITS_IN_FILE, "T2": "furlong"}),
     "'furlong' is no unit of air_temperature"),
    (dict(T2={"standard_name": "air_temperature"},
          x={"standard_name": "projection_y_coordinate"}),
     "ordered time, y, x"),
    (dict(x={"units": "degrees_north"}), "ordered time, y, x"),
    (dict(more={"variables": {**GRID["variables"], "shortwave": "RS"}}),
     "has no variable RS; it has"),
    (dict(more={"elevation": "ELEV"}), "has no variable ELEV"),
    (dict(shape=(1, 2)), "at least two rows and two columns"),
    (dict(x={"units": "km"}), "its coordinates are in km"),
    (dict(crs="EPSG:4326", west=LON - 0.02, north=LAT + 0.02, dx=0.1, dy=0.1,
          x={"units": "m"}), "its coordinates are in m"),
    (dict(time={"units": "hours"}), "no units such as hours since"),
    (dict(time={"calendar": "noleap"}), "the calendar noleap"),
])
def test_grids_that_cannot_be_read(change, said, tmp_path):
    assert "met.nc" in refused(tmp_path, said, by=gridded, **change)


@pytest.mark.parametrize("stamp", ["start", "end"])
def test_time_bounds_say_where_a_stamp_lies(stamp, tmp_path):
    raster(tmp_path / "met.nc", weather(24), X - 2000, Y + 1500, 5000, 5000,
           stamp="end")
    with netCDF4.Dataset(tmp_path / "met.nc", "a") as nc:
        nc.createDimension("bnds", 2)
        nc["time"].bounds = "time_bnds"
        ends = nc["time"][:]
        nc.createVariable("time_bnds", "f8", ("time", "bnds"))[:] = np.stack(
            [ends - 1, ends], axis=1)
    chosen = options(tmp_path, GRID, stamp=stamp)
    if stamp == "end":
        add_forcing(small_case(), chosen, period())
    else:
        with pytest.raises(ForcingError, match="not at the start of its int"):
            add_forcing(small_case(), chosen, period(23, START + HOUR))


def test_a_little_rain_below_nothing(tmp_path):
    """Files that store numbers as whole numbers with a scale miss 0."""
    values = weather(24)
    values["precipitation"] = np.full(24, -4e-4)
    case, said = gridded(tmp_path, values=values)
    assert (case.forcing.values["precipitation"] == 0).all()
    assert "precipitation 24" in said
    values["precipitation"] = np.full(24, -0.02)
    refused(tmp_path, "precipitation: 24 records", by=gridded, values=values)


def test_a_grid_with_uneven_rows(tmp_path):
    raster(tmp_path / "met.nc", weather(24), X - 2000, Y + 9000, 5000, 5000,
           shape=(3, 2))
    with netCDF4.Dataset(tmp_path / "met.nc", "a") as nc:
        nc["y"][1] += 700
    with pytest.raises(ForcingError, match="not evenly spaced"):
        add_forcing(small_case(), options(tmp_path, GRID), period())


def test_a_file_that_is_no_netcdf(tmp_path):
    (tmp_path / "met.nc").write_text("x")
    with pytest.raises(ForcingError, match="met.nc: cannot be read"):
        add_forcing(small_case(), options(tmp_path, GRID), period())


def test_a_gap_in_a_grid(tmp_path):
    values = weather(24)
    values["longwave"] = np.linspace(300, 323, 24)
    broken = {**values, "longwave": values["longwave"].copy()}
    broken["longwave"][6] = -9999
    refused(tmp_path, "longwave: 1 record", "2016-06-01 06:00", by=gridded,
            values=broken)
    case, _ = gridded(tmp_path, values=broken, more={"fill_gaps_up_to": 1})
    points = case.forcing.points(case.grid.crs)
    assert points.values["longwave"][:, 0] == pytest.approx(
        values["longwave"], abs=1e-3)


# ----------------------------- the standard case -----------------------
def same_forcing(a, b):
    assert (a.form, a.start, a.step, a.names, a.crs, a.interpolation,
            a.settings, a.record, a.sources) == (
        b.form, b.start, b.step, b.names, b.crs, b.interpolation,
        b.settings, b.record, b.sources)
    for name in ("x", "y", "elevation", "needed"):
        x, y = getattr(a, name), getattr(b, name)
        assert (x is None) == (y is None)
        if x is not None:
            assert x.dtype == y.dtype and x.tobytes() == y.tobytes(), name
    assert list(a.values) == list(b.values)
    for name, x in a.values.items():
        assert x.dtype == b.values[name].dtype
        assert x.tobytes() == b.values[name].tobytes(), name


@pytest.mark.parametrize("make", [forced, gridded])
def test_a_case_with_forcing_survives_a_round_trip(make, tmp_path):
    first, _ = make(tmp_path)
    write_case(first, tmp_path / "a")
    second = read_case(tmp_path / "a")
    same(first, second)
    same_forcing(first.forcing, second.forcing)
    write_case(second, tmp_path / "b")
    same_forcing(first.forcing, read_case(tmp_path / "b").forcing)
    manifest = json.loads((tmp_path / "a" / "manifest.json").read_text())
    assert manifest["forcing"]["form"] == first.forcing.form
    assert manifest["forcing"]["units"]["precipitation"] == "mm"
    assert "forcing.nc" in manifest["files"]


def test_other_programs_find_time_and_place(tmp_path):
    case, _ = forced(tmp_path)
    write_case(case, tmp_path / "a")
    with netCDF4.Dataset(tmp_path / "a" / "forcing.nc") as nc:
        assert nc.featureType == "timeSeries"
        time = nc["time"]
        first = netCDF4.num2date(time[0], time.units, time.calendar)
        assert (first.year, first.month, first.day, first.hour) == (
            2016, 6, 1, 0)
        bounds = nc[time.bounds]
        assert (np.diff(bounds[:], axis=1) == 3600).all()
        assert (bounds[1:, 0] == bounds[:-1, 1]).all()
        assert nc["precipitation"].cell_methods == "time: sum"
        assert nc["shortwave"].cell_methods == "time: mean"
        assert nc["air_temperature"].units == "degC"


@pytest.mark.parametrize("change, said", [
    (lambda f: replace(f, form="radar"), "form"),
    (lambda f: replace(f, values={k: v for k, v in f.values.items()
                                  if k != "longwave"}), "longwave"),
    (lambda f: replace(f, values={**f.values, "snow": f.values["longwave"]}),
     "snow"),
    (lambda f: replace(f, values={
        **f.values, "wind_speed": f.values["wind_speed"][:-1]}), "shape"),
    (lambda f: replace(f, values={
        **f.values, "wind_speed": f.values["wind_speed"] - 9}),
     "wind_speed"),
    (lambda f: replace(f, values={
        **f.values, "wind_speed": f.values["wind_speed"] * np.nan}),
     "wind_speed"),
    (lambda f: replace(f, elevation=np.array([np.nan])), "elevation"),
    (lambda f: replace(f, names=("a b",)), "name"),
    (lambda f: replace(f, step=timedelta(0)), "step"),
    (lambda f: replace(f, start=f.start.replace(tzinfo=None)), "UTC"),
    (lambda f: replace(f, interpolation="spline"), "spline"),
    (lambda f: replace(f, sources=("nowhere",)), "nowhere"),
])
def test_forcing_that_a_case_refuses(change, said, tmp_path):
    case, _ = forced(tmp_path)
    case.forcing = change(case.forcing)
    with pytest.raises(CaseError) as exc:
        write_case(case, tmp_path / "a")
    assert "forcing" in str(exc.value) and said in str(exc.value)


def test_a_grid_that_needs_no_cell_is_refused(tmp_path):
    case, _ = gridded(tmp_path)
    case.forcing = replace(case.forcing,
                           needed=np.zeros_like(case.forcing.needed))
    with pytest.raises(CaseError, match="no cell"):
        write_case(case, tmp_path / "a")


def test_a_case_without_forcing_reads_as_before(tmp_path):
    write_case(small_case(), tmp_path / "a")
    path = tmp_path / "a" / "manifest.json"
    manifest = json.loads(path.read_text())
    assert manifest.pop("forcing") is None
    path.write_text(json.dumps(manifest))
    assert read_case(tmp_path / "a").forcing is None


# ----------------------------- DHSVM's files ---------------------------
def records(path):
    """The records of a station file, as DHSVM reads them: {the start of a
    step: six 4-byte floats}."""
    found = {}
    for line in path.read_text().splitlines():
        date, *numbers = line.split()
        month, day, rest = date.split("/")
        year, hour = rest.split("-")
        hour, minute = hour.split(":")
        found[datetime(int(year), int(month), int(day), int(hour),
                       int(minute))] = [np.float32(float(v))
                                        for v in numbers]
    return found


def test_the_files_of_a_station(tmp_path):
    values = weather(24)
    values["precipitation"] = np.linspace(0, 4.6, 24)
    case, _ = forced(tmp_path, values)
    write_station_files(case, tmp_path / "dhsvm", period(), -8)
    found = records(tmp_path / "dhsvm" / "valley.txt")
    assert list(found) == [datetime(2016, 5, 31, 16) + i * HOUR
                           for i in range(24)]
    rows = np.array(list(found.values()))
    assert rows.shape == (24, 6)
    for i, name in enumerate(NAMES):
        scale = 1000 if name == "precipitation" else 1
        assert rows[:, i] == pytest.approx(
            np.asarray(values[name], "float32") / scale, rel=1e-6, abs=1e-9)
    lines = station_entries(case, tmp_path / "dhsvm")
    assert dict(line.split(" = ") for line in lines) == {
        "Number of Stations": "1", "Station Name 1": "valley",
        "North Coordinate 1": "3896366", "East Coordinate 1": "266633",
        "Elevation 1": "731.5",
        "Station File 1": f"{tmp_path / 'dhsvm'}/valley.txt"}


def test_numbers_of_a_table_come_out_as_they_went_in(tmp_path):
    """The numbers of the table, precipitation in m among them, as 4-byte
    floats."""
    rng = np.random.default_rng(5)
    values = weather(240)
    values["precipitation"] = np.round(rng.gamma(0.2, 3, 240), 1)
    values["wind_speed"] = np.round(rng.uniform(0, 9, 240), 3)
    case, _ = forced(tmp_path, values, when=period(240))
    write_station_files(case, tmp_path / "dhsvm", period(240), -5)
    ours = records(tmp_path / "dhsvm" / "valley.txt")
    theirs = records(tmp_path / "valley.txt")
    assert {k + HOUR: v for k, v in ours.items()} == theirs


@pytest.mark.parametrize("model_step", [1, 3])
@pytest.mark.parametrize("model_clock", [0, -8, 5.75])
@pytest.mark.parametrize("stamp, clock", [("end", 0), ("start", 0),
                                          ("end", -5), ("start", 9)])
def test_an_hour_of_rain_falls_in_its_step(stamp, clock, model_clock,
                                           model_step, tmp_path):
    """Rain between 13:00 and 14:00 UTC."""
    values = weather(24)
    values["precipitation"][13] = 8.0
    when = period(24 // model_step, step=model_step * HOUR)
    case, _ = forced(tmp_path, values, when=when, stamp=stamp,
                     utc_offset_hours=clock,
                     table_=dict(stamp=stamp, clock=clock))
    write_station_files(case, tmp_path / "dhsvm", when, model_clock)
    found = records(tmp_path / "dhsvm" / "valley.txt")
    wet = {k: v[5] for k, v in found.items() if v[5]}
    step = datetime(2016, 6, 1, 13 - 13 % model_step)
    assert wet == {step + model_clock * HOUR: np.float32(0.008)}
    assert len(found) == 24 // model_step


def test_a_longer_step_takes_means_and_sums(tmp_path):
    values = weather(24)
    values["wind_speed"] = np.arange(24.0)
    values["precipitation"] = np.arange(24.0) / 10
    when = period(4, step=6 * HOUR)
    case, _ = forced(tmp_path, values, when=when)
    assert case.forcing.step == HOUR        # the case keeps the hours
    write_station_files(case, tmp_path / "dhsvm", when, 0)
    rows = np.array(list(records(
        tmp_path / "dhsvm" / "valley.txt").values()))
    assert rows[:, 1] == pytest.approx([2.5, 8.5, 14.5, 20.5])
    assert rows[:, 5] == pytest.approx([.0015, .0051, .0087, .0123])
    assert rows[:, 5].sum() * 1000 == pytest.approx(
        values["precipitation"].sum(), rel=1e-6)


def test_a_uniform_grid_and_one_station_give_the_same_file(tmp_path):
    values = weather(24)
    values["precipitation"] = np.arange(24.0) / 10
    # the unit of the grid is that of the table, so nothing is converted
    columns = [*COLUMNS[:-1], {"precipitation": "m"}]
    station, _ = forced(tmp_path, values, columns=columns)
    grid = small_case().grid
    grid, _ = gridded(tmp_path, values=values, west=grid.west - 2460,
                      north=grid.north + 2455,
                      units={**UNITS_IN_FILE, "T2": "degC"})
    assert grid.forcing.needed.sum() == 4
    for case, name in ((station, "s"), (grid, "g")):
        write_station_files(case, tmp_path / name, period(), 0)
    first, = (tmp_path / "s").iterdir()
    others = sorted((tmp_path / "g").iterdir())
    assert len(others) == 4
    assert all(p.read_text() == first.read_text() for p in others)


def test_what_dhsvm_cannot_take(tmp_path):
    case, _ = forced(tmp_path)
    with pytest.raises(ForcingFileError, match="253"):
        station_entries(case, tmp_path / ("x" * 240))
    with pytest.raises(ForcingFileError, match="up to its first #"):
        station_entries(case, tmp_path / "run #2")
    with pytest.raises(ForcingFileError, match="which are not the 12 steps"):
        write_station_files(case, tmp_path, period(12), 0)
    f = case.forcing
    count = MAX_STATIONS + 1
    case.forcing = replace(
        f, names=tuple(f"s{i}" for i in range(count)),
        x=np.repeat(f.x, count), y=np.repeat(f.y, count),
        elevation=np.repeat(f.elevation, count),
        values={k: np.repeat(v, count, axis=1) for k, v in f.values.items()})
    for write in (lambda: station_entries(case, tmp_path),
                  lambda: write_station_files(case, tmp_path, period(), 0)):
        with pytest.raises(ForcingFileError, match="1,001 stations"):
            write()


def cell_in_dhsvm(entries, grid):
    """Row and column of station 1 as InitMetSources.c:182-183 finds them:
    the position and the cell size are 4-byte floats."""
    found = dict(line.split(" = ") for line in entries)
    y, x = (float(np.float32(found[f"{key} Coordinate 1"]))
            for key in ("North", "East"))
    size = float(np.float32(grid.dy))
    places = ((grid.north - 0.5 * size - y) / size,
              (x - (grid.west + 0.5 * size)) / size)
    return tuple(int(np.copysign(np.floor(abs(v) + 0.5), v)) for v in places)


@pytest.mark.parametrize("row, col, written", [
    # one cell beyond the last row or column: InitInterpolationWeights.c:70-79
    # takes that for a cell of the grid and reads the maps past their end
    ("rows", 0, (1, 0)), ("rows", 2, (1, 0)), ("rows", "cols", (1, 0)),
    (2, "cols", (0, 1)), (0, "cols", (0, 1)),
    # every other cell is one of the grid or known to be none
    (0, 0, (0, 0)), (-1, 2, (0, 0)), (2, -1, (0, 0)), (-1, "cols", (0, 0)),
    ("rows", -1, (0, 0))])
@pytest.mark.parametrize("off", [-0.45, 0, 0.45])
def test_a_station_beside_the_last_row_or_column(row, col, written, off,
                                                 tmp_path):
    case, _ = forced(tmp_path)
    grid = case.grid
    row, col = (getattr(grid, v) if isinstance(v, str) else v
                for v in (row, col))
    case.forcing = replace(
        case.forcing, y=np.array([grid.north - (row + 0.5 + off) * grid.dy]),
        x=np.array([grid.west + (col + 0.5 - off) * grid.dx]))
    entries = station_entries(case, tmp_path)
    assert cell_in_dhsvm(entries, grid) == (row + written[0],
                                            col + written[1])
    said = forcing_notes(case)
    if any(written):
        assert len(said) == 1 and "valley" in said[0]
        return
    assert said == []       # and the position is the one that was given
    points = case.forcing.points(grid.crs)
    found = dict(line.split(" = ") for line in entries)
    assert float(found["North Coordinate 1"]) == points.y[0]
    assert float(found["East Coordinate 1"]) == points.x[0]


def test_stations_beside_the_grid_are_named(tmp_path):
    case, _ = forced(tmp_path)
    grid, f = case.grid, case.forcing
    count = 9
    case.forcing = replace(
        f, names=tuple(f"s{i}" for i in range(count)),
        x=np.full(count, grid.west + grid.dx),
        y=np.full(count, grid.north - (grid.rows + 0.5) * grid.dy),
        elevation=np.repeat(f.elevation, count),
        values={k: np.repeat(v, count, axis=1) for k, v in f.values.items()})
    note, = forcing_notes(case)
    assert "s0, s1, s2, s3, s4 and 4 more" in note
    assert "InitInterpolationWeights.c:70-79" in note


@pytest.mark.parametrize("count, around", [
    (600, True), (600, False), (510, False)])
def test_stations_that_give_no_cell_a_weight(count, around, tmp_path):
    """DHSVM rounds the weight of a station to whole numbers of 255: of 600
    stations at about one distance none is left, and it divides by 0. With
    510 at one place each weight is a half, and DHSVM's sum of so many
    numbers brings it just below."""
    case, _ = forced(tmp_path)
    f = case.forcing

    def many(count):
        angle = np.linspace(0, 2 * np.pi * around, count, endpoint=False)
        return replace(
            f, names=tuple(f"s{i}" for i in range(count)),
            x=f.x[0] + 5e4 * np.cos(angle), y=f.y[0] + 5e4 * np.sin(angle),
            elevation=np.repeat(f.elevation, count),
            values={k: np.repeat(v, count, axis=1)
                    for k, v in f.values.items()})
    case.forcing = many(count)
    with pytest.raises(ForcingFileError, match="no weight"):
        station_entries(case, tmp_path)
    case.forcing = replace(case.forcing, interpolation="nearest")
    assert len(station_entries(case, tmp_path)) == 1 + 5 * count
    case.forcing = many(400)
    assert len(station_entries(case, tmp_path)) == 1 + 5 * 400


# ----------------------------- the configuration -----------------------
def test_the_forcing_section(tmp_path):
    found = options(tmp_path, wind_height_m=10)
    assert found.form == "stations" and found.stamp == "end"
    assert found.utc_offset == timedelta(hours=-5)
    station, = found.stations
    assert (station.name, station.x, station.y, station.elevation) == (
        "valley", X, Y, 731.5)
    assert station.path == (tmp_path / "valley.txt").resolve()
    assert found.interpolation == "inverse_distance"
    assert found.longest_gap == 0 and found.wind_height == 10
    found = options(tmp_path, GRID, interpolation="inverse_distance")
    assert found.path == (tmp_path / "met.nc").resolve()
    assert found.interpolation == "inverse_distance"
    assert options(tmp_path, GRID).interpolation == "nearest"
    assert parse_config(GOOD, tmp_path).forcing is None
    assert parse_config(changed("forcing", None), tmp_path).forcing is None


def without(section, key):
    return {k: v for k, v in section.items() if k != key}


@pytest.mark.parametrize("section, said", [
    (without(FORCING, "form"), "forcing.form: is missing"),
    ({**FORCING, "form": "radar"}, "forcing.form: must be one of stations, "
     "grid, aorc, nldas2"),
    (without(FORCING, "utc_offset_hours"),
     "forcing.utc_offset_hours: is missing"),
    ({**FORCING, "utc_offset_hours": 30}, "forcing.utc_offset_hours: must be"),
    ({**FORCING, "utc_offset_hours": "EST"},
     "forcing.utc_offset_hours: must be"),
    (without(FORCING, "stamp"), "forcing.stamp: is missing"),
    ({**FORCING, "stamp": "middle"}, "forcing.stamp: must be one of start, "
     "end"),
    (without(FORCING, "stations"), "forcing.stations: is missing"),
    ({**FORCING, "stations": []}, "forcing.stations: must be a list"),
    ({**FORCING, "stations": [STATION, STATION]}, "'valley' is there twice"),
    ({**FORCING, "stations": [without(STATION, "x")]},
     "forcing.stations.valley.x: is missing"),
    ({**FORCING, "stations": [without(STATION, "elevation_m")]},
     "forcing.stations.valley.elevation_m: is missing"),
    ({**FORCING, "stations": [{**STATION, "elevation_m": 12000}]},
     "forcing.stations.valley.elevation_m: must be"),
    ({**FORCING, "stations": [{**STATION, "lat": 35}]},
     "forcing.stations.valley.lat: unknown key"),
    ({**FORCING, "stations": [{**STATION, "x": -83.5, "y": 35.2}]},
     "are they degrees?"),
    ({**FORCING, "stations": [{**STATION, "name": "a b"}]},
     "forcing.stations.1.name: may hold only"),
    (without(FORCING, "columns"), "forcing.columns: is missing"),
    ({**FORCING, "columns": COLUMNS[1:]}, "forcing.columns: no column holds "
     "the time"),
    ({**FORCING, "columns": COLUMNS[:-1]}, "no column holds precipitation"),
    ({**FORCING, "columns": [*COLUMNS, COLUMNS[-1]]},
     "two columns hold precipitation"),
    ({**FORCING, "columns": [*COLUMNS, {"snow": "m"}]}, "'snow'"),
    ({**FORCING, "columns": [*COLUMNS[:-1], {"precipitation": "inches of"}]},
     "'inches of' is no unit of precipitation"),
    ({**FORCING, "columns": [{"time": "%H:%M %Z"}, *COLUMNS[1:]]},
     "utc_offset_hours"),
    ({**FORCING, "columns": [{"time": "%H:%M"}, *COLUMNS[1:]]},
     "has no year"),
    ({**FORCING, "header_lines": -1}, "forcing.header_lines: must be"),
    ({**FORCING, "fill_gaps_up_to": 1.5}, "forcing.fill_gaps_up_to: must be"),
    ({**FORCING, "interpolation": "spline"}, "forcing.interpolation: must be"),
    ({**FORCING, "on_clock_problem": "no"}, "must be one of stop, report"),
    ({**FORCING, "wind_height_m": 0}, "forcing.wind_height_m: must be"),
    ({**FORCING, "path": "met.nc"}, "forcing.path: is not used with form: "
     "stations"),
    ({**GRID, "stations": [STATION]}, "forcing.stations: is not used with "
     "form: grid"),
    (without(GRID, "path"), "forcing.path: is missing"),
    (without(GRID, "elevation"), "forcing.elevation: is missing"),
    (without(GRID, "variables"), "forcing.variables: is missing"),
    ({**GRID, "variables": without(GRID["variables"], "longwave")},
     "forcing.variables.longwave: is missing"),
    ({**GRID, "variables": {**GRID["variables"], "snow": "S"}},
     "forcing.variables.snow: unknown key"),
    ({**GRID, "crs": "EPSG:999999"}, "forcing.crs: not a coordinate system"),
    ({**GRID, "units": {}}, "forcing.units: unknown key"),
])
def test_one_mistake_in_the_forcing_section(section, said, tmp_path):
    found = problems(changed("forcing", section), tmp_path)
    assert len(found) == 1, found
    assert said in found[0]


def test_the_units_of_a_grid_can_come_from_the_configuration(tmp_path):
    variables = {**GRID["variables"],
                 "air_temperature": {"name": "T2", "units": "K"}}
    case, _ = gridded(tmp_path, units={**UNITS_IN_FILE, "T2": "K"},
                      more={"variables": variables})
    assert case.forcing.values["air_temperature"][0, 0, 0] < 30
    found = problems(changed("forcing", {**GRID, "variables": {
        **variables, "air_temperature": {"name": "T2", "units": "ell"}}}),
        tmp_path)
    assert found == ["forcing.variables.air_temperature: 'ell' is no unit "
                     "of air_temperature; expected one of degC, K, degF"]


def test_a_missing_file_is_reported_by_validate(tmp_path):
    for section, key in ((FORCING, "forcing.stations.valley.path"),
                         (GRID, "forcing.path")):
        with pytest.raises(ConfigError) as exc:
            parse_config(changed("forcing", section), tmp_path,
                         check_files=True)
        assert any(p.startswith(f"{key}: no such file")
                   for p in exc.value.problems)


def test_the_forcings_of_the_template(tmp_path):
    """AORC is the active one. NLDAS-2 and the two for files of the user are
    comments, and each can take its place."""
    text = template_text()
    assert yaml.safe_load(text)["forcing"] == {"form": "aorc"}
    path = tmp_path / "case.yaml"
    for form in ("aorc", "nldas2", "stations", "grid"):
        lines = text.splitlines()
        if form != "aorc":
            first = lines.index(f"  # form: {form}")
            last = next(i for i in range(first, len(lines)) if not lines[i])
            lines[first:last] = [line.replace("  # ", "  ", 1)
                                 for line in lines[first:last]]
            lines = [line for line in lines
                     if not line.startswith("  form: aorc")]
        path.write_text("\n".join(lines))
        assert load_config(path).forcing.form == form


# ----------------------------- the command -----------------------------
def forced_case(tmp_path, **more):
    path = configuration(tmp_path)
    data = yaml.safe_load(path.read_text())
    data["period"] = {"start": "2016-06-01", "end": "2016-06-02",
                      "timestep_minutes": 60}
    data["forcing"] = {**FORCING, **more}
    path.write_text(yaml.safe_dump(data))
    return path


def test_build_with_a_station(tmp_path, capsys):
    table(tmp_path / "valley.txt", weather(24))
    path = forced_case(tmp_path)
    assert main(["validate", str(path)]) == 0
    assert "forcing    stations, valley" in capsys.readouterr().out
    assert main(["build", str(path)]) == 0
    out = capsys.readouterr().out
    assert "forcing: 1 station" in out
    case = read_case(tmp_path / "out" / "standard_case")
    assert case.forcing.values["air_temperature"].shape == (24, 1)


def test_build_reports_forcing_that_cannot_be_used(tmp_path, capsys):
    values = weather(24)
    values["air_temperature"][3] = -999
    table(tmp_path / "valley.txt", values)
    assert main(["build", str(forced_case(tmp_path))]) == 1
    assert "air_temperature: 1 record" in capsys.readouterr().err
    assert not (tmp_path / "out" / "standard_case").exists()
