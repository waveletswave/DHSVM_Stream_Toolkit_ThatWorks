"""NLDAS-2: what an hour of the case is made of, what is asked of NASA's
service, who asks, and what is refused. A server on this computer stands in
for the service."""

import json
import re
import threading
import time
from dataclasses import replace
from datetime import datetime, timedelta, timezone
from urllib.parse import parse_qs

import netCDF4
import numpy as np
import pytest
import yaml
from pyproj import Transformer
from test_config import changed, problems
from test_downloads import Server
from test_forcing import same_forcing, sun
from test_prism import LEFT
from test_prism import write_map as month_map
from test_routing import configuration
from test_standard_case import case as small_case
from test_standard_case import same

from forktail import downloads, nldas2, prism
from forktail.cli import main
from forktail.config import Period, parse_config
from forktail.downloads import DownloadError
from forktail.forcing import ForcingError, add_forcing
from forktail.standard_case import FORCING_VALUES, read_case, write_case

UTC = timezone.utc
HOUR = timedelta(hours=1)
STEP = np.timedelta64(1, "h")
SHAPE = (224, 464)
# The variables with their units, and the title that the service gives them
NAMES = {
    "Tair": ("K", "2-meter above ground Temperature"),
    "Qair": ("kg kg-1", "2-meter above ground Specific humidity"),
    "PSurf": ("Pa", "Surface pressure"),
    "Wind_E": ("m s-1", "10-meter above ground Zonal wind speed"),
    "Wind_N": ("m s-1", "10-meter above ground Meridional wind speed"),
    "SWdown": ("W m-2", "Shortwave radiation flux downwards (surface)"),
    "LWdown": ("W m-2", "Longwave radiation flux downwards (surface)"),
    "Rainf": ("kg m-2", "Total precipitation")}
NLDAS2 = {"form": "nldas2"}
TOKEN = "eyJ0eXAi.good_Token-of~the/tests+1.AbCdEfGhIjKlMnOpQrStUvWxYz012345=="
NEW_YEAR = datetime(2016, 1, 1, tzinfo=UTC)
DAY = Period(NEW_YEAR + 24 * HOUR, NEW_YEAR + 48 * HOUR, HOUR)
OVER_NEW_YEAR = Period(NEW_YEAR - 12 * HOUR, NEW_YEAR + 12 * HOUR, HOUR)
CELL = (81, 331)        # the one around the small case


# ----------------------------- the service -----------------------------
def moment(text):
    return np.datetime64(text, "h")


def place(row, col):
    """The centre of a cell of NLDAS-2, in degrees north and east."""
    return 25.0625 + np.asarray(row) / 8, -124.9375 + np.asarray(col) / 8


def numbers(name, hour, row, col):
    """What the made-up service has of a variable, ``hour`` counted from 1970
    on. Each number depends on the hour and on the cell, so that one from
    another hour or another cell shows. The longwave stands still for three
    hours, as it does in NLDAS-2."""
    hour = np.asarray(hour)
    if name == "SWdown":    # 0.7 of the sun above the air at the moment
        height, distance = sun(np.asarray(hour, "datetime64[h]"),
                               *place(row, col))
        return 0.7 * 1361 * distance * height
    return {
        "Tair": 280 + hour * 7 % 97 / 10 + (row * 5 + col * 3) % 31 / 10,
        "Qair": 0.0048 + hour % 11 * 1e-4 + (row + col) % 5 * 1e-4,
        "PSurf": 92000.0 + hour % 13 * 10 + (row * 3 + col) % 17 * 10,
        "Wind_E": 2 + hour % 9 / 10 + row % 5 / 10,
        "Wind_N": -3 + hour * 2 % 17 / 10 - col % 3 / 10,
        "LWdown": 300 + hour // 3 * 11 % 101 / 10 + (row + 2 * col) % 19 / 10,
        "Rainf": np.where(hour % 5 == 0,
                          1 + (row * 7 + col * 11) % 23 / 10, 0.0)}[name]


def height(row, col):
    """The made-up terrain, close to that of the small case."""
    return 820.0 + np.asarray(row) % 9 * 3 + np.asarray(col) % 7


class Service(Server):
    """NASA's service for series and, as a file, its map of the heights."""

    def __init__(self, folder):
        super().__init__(folder)
        self.end = moment("2016-12-17T12")      # its last record
        self.lacks = ()         # hours before it that it does not have yet
        self.head = {}          # lines of the head that read otherwise
        self.change = {}        # {variable: what is done to (hours, numbers)}
        self.signed = []        # (path, what signed the request in)

    def found(self, address, asked):
        self.signed.append((address.path, asked.get("Authorization")))
        if address.path != "/timeseries":
            return super().found(address, asked)
        if asked.get("Authorization") != f"Bearer {TOKEN}":
            return 403, {}, json.dumps({
                "code": "401", "message": "Bad or missing token", "context":
                f"not taken: {asked.get('Authorization')}"}, indent=2).encode()
        query = {key: v for key, (v,) in parse_qs(address.query).items()}
        name = query["data"].removeprefix("NLDAS_FORA0125_H_2_0_")
        lat, lon = json.loads(query["location"])
        row, col = round((lat - 25.0625) * 8), round((lon + 124.9375) * 8)
        first, last = map(moment, query["time"].split("/"))
        hours = np.arange(max(first, moment("1979-01-01T13")),
                          min(last, self.end) + STEP)
        hours = hours[~np.isin(hours, np.array(self.lacks, hours.dtype))]
        if name not in NAMES or not len(hours):
            return 404, {}, (f"Data, {query['data']}, was not found for the "
                             f"requested time range {query['time']}."
                             ).encode()
        values = np.array(np.broadcast_to(numbers(
            name, hours.astype(int), row, col), hours.shape), "float64")
        if name in self.change:
            self.change[name](hours, values)
        unit, title = NAMES[name]
        ends = [str(v).replace("T", " ") + ":00:00" for v in (hours[0],
                                                              hours[-1])]
        head = {"prod_name": "NLDAS_FORA0125_H.2.0",
                "doi": "10.5067/THUF4J1RLSYG", "param_short_name": name,
                "param_name": title, "unit": unit, "undef": "-9999",
                "begin_time": ends[0], "end_time": ends[1], "lat": str(lat),
                "lon": str(lon), "lat_resolution": "0.125",
                "lon_resolution": "0.125", "mean": f"{values.mean():.4e}",
                "Request_time": "2027-01-01 08:26:06", **self.head}
        return 200, {}, "\n".join([
            *(f"{key},{v}" for key, v in head.items()), "",
            "Timestamp (UTC),Data",
            *(f"{h}:00,{v:.6g}".replace("T", " ") for h, v in
              zip(hours.astype(str), values)), ""]).encode()


def write_map(folder, change=None):
    """The map of the heights as NASA lays it out; ``change`` gets its
    numbers as (row, column)."""
    folder.mkdir(exist_ok=True)
    values = np.ma.masked_invalid(height(*np.indices(SHAPE)))
    if change is not None:
        change(values)
    with netCDF4.Dataset(folder / "heights.nc4", "w") as nc:
        for name, size in (("time", 1), ("lat", SHAPE[0]), ("lon", SHAPE[1])):
            nc.createDimension(name, size)
        for name, axis in zip(("lat", "lon"), place(*map(np.arange, SHAPE))):
            nc.createVariable(name, "f4", name)[:] = axis
        ground = nc.createVariable("NLDAS_elev", "f4", ("time", "lat", "lon"),
                                   fill_value=-9999)
        ground.units = "m"
        ground[0] = values
    return folder


@pytest.fixture(scope="module")
def made(tmp_path_factory):
    return write_map(tmp_path_factory.mktemp("nasa"))


@pytest.fixture
def service(made, monkeypatch):
    monkeypatch.setattr(downloads, "WAIT", 0)
    monkeypatch.setenv("EARTHDATA_TOKEN", TOKEN)
    with Service(made) as running:
        monkeypatch.setattr(nldas2, "ADDRESS", running.address + "timeseries")
        monkeypatch.setattr(nldas2, "HEIGHTS", running.address + "heights.nc4")
        yield running


def weathered(tmp_path, when=DAY, most=None, case=None, **more):
    """The small case with the weather of NLDAS-2, and what is said."""
    case, said = case or small_case(), []
    options = parse_config(changed("forcing", {**NLDAS2, **more}),
                           tmp_path).forcing
    notes = add_forcing(case, options, when, most, cache=tmp_path / "cache",
                        say=said.append)
    return case, "\n".join(said + notes)


def wide_case(size=8000.0):
    """The small case with cells so wide that its nine cells, three by three,
    lie in several of NLDAS-2."""
    case = small_case()
    case.grid = replace(case.grid, dx=size, dy=size)
    return case


def served(forcing):
    """The cells of NLDAS-2 that the basin uses: their places in the case and
    their rows and columns in the product."""
    return [(i, j, round((forcing.y[i] - 25.0625) * 8),
             round((forcing.x[j] + 124.9375) * 8))
            for i, j in zip(*np.nonzero(forcing.needed))]


def asked(service):
    """What the service was asked for: variable, place and time."""
    queries = [parse_qs(path.partition("?")[2]) for _, path in service.asked
               if path.startswith("/timeseries")]
    return sorted((q["data"][0].removeprefix("NLDAS_FORA0125_H_2_0_"),
                   q["location"][0], q["time"][0]) for q in queries)


# ----------------------------- the hours -------------------------------
def expected(name, hour, row, col):
    """What the hour that starts at ``hour`` holds, from the numbers at its
    two ends."""
    ends = [{key: float(f"{numbers(key, h, row, col):.6g}") for key in NAMES}
            for h in (hour, hour + 1)]
    if name == "precipitation":
        return ends[1]["Rainf"]
    if name == "longwave":
        return ends[0]["LWdown"]

    def humidity(at):
        q, p, t = at["Qair"], at["PSurf"], at["Tair"] - 273.15
        vapour = q * p / (0.62198 + 0.37802 * q)
        return min(100, 100 * vapour / (
            611.2 * np.exp(17.62 * t / (243.12 + t))))
    made = {"air_temperature": lambda at: at["Tair"] - 273.15,
            "wind_speed": lambda at: np.hypot(at["Wind_E"], at["Wind_N"]),
            "relative_humidity": humidity,
            "shortwave": lambda at: at["SWdown"]}[name]
    mean = (made(ends[0]) + made(ends[1])) / 2
    if name != "shortwave" or not mean:
        return mean
    # as the sun goes between the two moments, second by second
    seconds = np.datetime64(hour, "h") + np.arange(3601).astype(
        "timedelta64[s]")
    up = sun(seconds, *place(row, col))[0]
    return mean * up.mean() / up[[0, -1]].mean()


@pytest.mark.parametrize("when", [DAY, OVER_NEW_YEAR])
def test_an_hour_holds_what_nldas2_says_at_its_ends(when, service, tmp_path):
    case, said = weathered(tmp_path, when, case=wide_case())
    forcing = case.forcing
    assert (forcing.form, forcing.start, forcing.step) == (
        "grid", when.start, HOUR)
    cells, lit = served(forcing), 0
    assert len(cells) > 4
    first = int(when.start.timestamp()) // 3600
    for i, j, row, col in cells:
        for hour in range(24):
            for name in FORCING_VALUES:
                found = forcing.values[name][hour, i, j]
                wanted = expected(name, first + hour, row, col)
                assert found == pytest.approx(
                    wanted, abs=0.6 if name == "shortwave" else 2e-3), (
                        name, hour)
            lit += forcing.values["shortwave"][hour, i, j] > 10
    assert lit >= 8 * len(cells)        # and it was day
    assert "0.0% of the records with shortwave" in said


def test_an_hour_of_rain_is_the_one_before_its_stamp(service, tmp_path):
    def one_hour(hours, values):
        values[:] = np.where(hours == moment("2016-01-02T07"), 12.5, 0)
    service.change["Rainf"] = one_hour
    case, _ = weathered(tmp_path)
    rain = case.forcing.points(case.grid.crs).values["precipitation"]
    assert rain[6] == pytest.approx(12.5) and rain.sum() == rain[6].sum()


def test_a_period_from_the_first_record_on(service, tmp_path):
    """The first hour of all begins at 13 UTC."""
    start = datetime(1979, 1, 1, 13, tzinfo=UTC)
    case, _ = weathered(tmp_path, Period(start, start + 24 * HOUR, HOUR))
    rain = case.forcing.points(case.grid.crs).values["precipitation"][:, 0]
    hour = int(start.timestamp()) // 3600
    assert rain == pytest.approx([
        expected("precipitation", hour + i, *CELL) for i in range(24)])


def test_the_longwave_is_that_at_the_start_of_an_hour(service, tmp_path):
    """It stands still for the three hours from 00, 03, ... on. The mean of
    two ends would bring that of the next three hours into the last one."""
    def steps(hours, values):
        values[:] = 200 + hours.astype(int) % 24 // 3 * 10
    service.change["LWdown"] = steps
    case, _ = weathered(tmp_path)
    found = case.forcing.points(case.grid.crs).values["longwave"][:, 0]
    assert found.tolist() == [200 + hour // 3 * 10 for hour in range(24)]


def test_air_above_saturation_counts_as_saturated(service, tmp_path):
    def wet(hours, values):     # 0.015 fills air of 20 degC
        values[hours >= moment("2016-01-02T12")] = 0.02
    service.change["Qair"] = wet
    case, said = weathered(tmp_path)
    found = case.forcing.points(case.grid.crs).values["relative_humidity"]
    assert found.max() == 100 and (found[12:] == 100).all()
    assert "of the humidity of NLDAS-2 lies above saturation" in said


# ----------------------------- the cells -------------------------------
def nearest_cells(case, without=()):
    """The cell of NLDAS-2, as a row and a column, that is the nearest to each
    cell of the basin, apart from those ``without`` data."""
    x, y = case.grid.centres(*np.nonzero(
        case.fields["basin_mask"].values == 1))
    cells = [tuple(cell) for cell in np.stack(np.mgrid[
        70:95, 320:345]).reshape(2, -1).T.tolist() if tuple(cell)
        not in without]
    lat, lon = place(*np.array(cells).T)
    cx, cy = Transformer.from_crs(4326, case.grid.crs, always_xy=True
                                  ).transform(lon, lat)
    return [cells[np.hypot(cx - a, cy - b).argmin()] for a, b in zip(x, y)]


def test_each_cell_of_the_basin_has_the_nearest_cell(service, tmp_path):
    case, said = weathered(tmp_path, case=wide_case())
    forcing, wanted = case.forcing, set(nearest_cells(case))
    assert forcing.crs.to_epsg() == 4326
    cells = served(forcing)
    assert {(row, col) for *_, row, col in cells} == wanted
    assert f"{len(wanted)} cells of NLDAS-2 serve the basin" in said
    # with the heights that the numbers are for, not those of the DEM
    for i, j, row, col in cells:
        assert forcing.elevation[i, j] == height(row, col)


def test_a_basin_far_from_the_heights_of_the_weather_is_told(service,
                                                             tmp_path):
    _, said = weathered(tmp_path)
    assert "its lapse rate" not in said
    assert "which NASA gives, 822 m" in said
    case = small_case()
    ground = case.fields["elevation"]
    case.fields["elevation"] = replace(ground, values=ground.values + 300)
    inside = case.fields["basin_mask"].values == 1
    mean = ground.values[inside].mean() + 300
    case, said = weathered(tmp_path, case=case)
    note, = (line for line in said.splitlines() if "its lapse rate" in line)
    assert (f"the basin lies at {mean:,.0f} m in the mean, {mean - 822:,.0f} "
            "m above the heights that the numbers of NLDAS-2 are for") in note
    assert "each degC/km of that is 0.3 degC in the basin" in note
    # no number is changed for it
    first, last = (case.forcing.points(case.grid.crs).values[
        "air_temperature"][i, 0] for i in (0, -1))
    hour = int(DAY.start.timestamp()) // 3600
    assert [first, last] == pytest.approx(
        [expected("air_temperature", hour + i, *CELL) for i in (0, 23)],
        abs=2e-3)


def test_the_heights_count_by_their_shares_of_the_basin(service, tmp_path):
    def steep(values):
        values[:] += 250 * (np.arange(SHAPE[0])[:, None] - 70)
    service.folder = write_map(tmp_path / "map", steep)
    case, said = weathered(tmp_path, case=wide_case())
    land = case.fields["elevation"].values[
        case.fields["basin_mask"].values == 1].mean()
    each = [height(row, col) + 250 * (row - 70)
            for row, col in nearest_cells(case)]
    below = np.mean(each) - land
    assert f"{below:,.0f} m below the heights that the numbers of" in said
    alike = [height(row, col) + 250 * (row - 70)        # each cell once
             for *_, row, col in served(case.forcing)]
    assert abs(np.mean(alike) - np.mean(each)) > 10


def without_height(rows, cols):
    """A change of the map: no height in these cells."""
    def change(values):
        values[rows, cols] = np.ma.masked
    return change


def test_cells_without_a_height(service, tmp_path):
    """Where the map has none, a model could not bring the temperature to the
    basin; the numbers are of no use then."""
    service.folder = write_map(tmp_path / "map", without_height(*CELL))
    with pytest.raises(ForcingError, match="missing_in_basin"):
        weathered(tmp_path)
    assert asked(service) == []
    case, said = weathered(tmp_path, missing_in_basin="nearest")
    assert "take the series of the nearest cell that has" in said
    (*_, row, col), = served(case.forcing)
    assert (row, col) != CELL and abs(row - 81) + abs(col - 331) == 1


def without_weather(service, monkeypatch, row, col):
    """No number of the service in a cell, which the map has a height for."""
    def empty(hours, values):
        values[:] = -9999
    found, wanted = service.found, "%5B{}%2C{}%5D".format(*place(row, col))

    def answer(address, headers):
        service.change = dict.fromkeys(
            NAMES, empty) if wanted in address.query else {}
        return found(address, headers)
    service.found = answer
    monkeypatch.setattr(nldas2, "AT_ONCE", 1)   # the change is for one


def test_cells_with_a_height_and_no_weather(service, tmp_path, monkeypatch):
    """There are some at capes and on islands."""
    without_weather(service, monkeypatch, *CELL)
    with pytest.raises(ForcingError, match="missing_in_basin"):
        weathered(tmp_path)
    case, said = weathered(tmp_path, missing_in_basin="nearest")
    assert "take the series of the nearest cell that has" in said
    (*_, row, col), = served(case.forcing)
    assert (row, col) != CELL
    for name in FORCING_VALUES:
        assert np.isfinite(case.forcing.points(case.grid.crs).values[
            name]).all()


def test_only_the_cell_without_weather_is_left_out(service, tmp_path,
                                                   monkeypatch):
    case = wide_case()
    cells = nearest_cells(case)
    without_weather(service, monkeypatch, *cells[0])
    case, _ = weathered(tmp_path, missing_in_basin="nearest", case=case)
    found = {(row, col) for *_, row, col in served(case.forcing)}
    assert found == set(nearest_cells(case, [cells[0]]))
    assert len(found & set(cells)) >= len(set(cells)) - 1 > 1


def test_a_basin_far_out_at_sea(service, tmp_path):
    service.folder = write_map(tmp_path / "map", without_height(
        slice(78, 85), slice(328, 335)))
    with pytest.raises(ForcingError, match="more than one and a half cells"):
        weathered(tmp_path, missing_in_basin="nearest")
    assert asked(service) == []


@pytest.mark.parametrize("north", [1_000_000.0, 7_500_000.0])
def test_a_basin_outside_of_nldas2(north, service, tmp_path):
    case = small_case()
    case.grid = replace(case.grid, north=north)
    for more, said in (({}, "missing_in_basin"), (
            {"missing_in_basin": "nearest"}, "more than one and a half")):
        with pytest.raises(ForcingError, match=said):
            weathered(tmp_path, case=case, **more)
    assert asked(service) == []


def test_too_many_cells_stop_before_anything_is_fetched(service, tmp_path):
    case, _ = weathered(tmp_path, case=wide_case())
    count = len(served(case.forcing))
    weathered(tmp_path, most=count, case=wide_case())
    service.asked = []
    with pytest.raises(ForcingError) as exc:
        weathered(tmp_path / "other", most=count - 1, case=wide_case())
    assert f"{count} cells" in str(exc.value)
    assert f"{count - 1} is the most" in str(exc.value)
    assert service.asked == []


def other_unit(path):
    with netCDF4.Dataset(path, "a") as nc:
        nc["NLDAS_elev"].units = "ft"


def other_place(path):
    with netCDF4.Dataset(path, "a") as nc:
        nc["lat"][:] = nc["lat"][::-1]


def half_a_cell_off(path):
    with netCDF4.Dataset(path, "a") as nc:
        nc["lon"][:] = nc["lon"][:] - 0.0625


def other_name(path):
    with netCDF4.Dataset(path, "a") as nc:
        nc.renameVariable("NLDAS_elev", "height")


@pytest.mark.parametrize("change", [other_unit, other_place, half_a_cell_off,
                                    other_name])
def test_a_map_of_the_heights_that_is_laid_out_in_another_way(
        change, service, tmp_path):
    service.folder = write_map(tmp_path / "map")
    change(service.folder / "heights.nc4")
    with pytest.raises(DownloadError, match="is not laid out as this version"):
        weathered(tmp_path)
    assert asked(service) == []


# ----------------------------- the download ----------------------------
def test_only_what_the_period_needs_is_fetched(service, tmp_path):
    _, said = weathered(tmp_path)
    assert asked(service) == sorted(
        (name, "[35.1875,-83.5625]",
         "2016-01-01T00:00:00/2016-01-03T00:00:00") for name in NAMES)
    assert "fetching 8 series in 1 cell" in said and "100% fetched" in said
    kept = {json.loads(path.read_text())["request"].get("variable"):
            path.parent for path in tmp_path.glob("cache/*/record.json")}
    assert sorted(kept, key=str) == sorted([*NAMES, None], key=str)
    record = json.loads((kept["Rainf"] / "record.json").read_text())
    assert record["request"] == {
        "product": "NLDAS_FORA0125_H.2.0", "address": nldas2.ADDRESS,
        "variable": "Rainf", "latitude": 35.1875, "longitude": -83.5625,
        "first": "2016-01-01T00", "last": "2016-01-03T00"}
    # what is kept can be read with any program
    lines = (kept["Rainf"] / "series.csv").read_text().splitlines()
    assert lines[0] == "Timestamp (UTC),Rainf" and len(lines) == 50
    hour = int(NEW_YEAR.timestamp()) // 3600
    when, value = lines[6].split(",")
    assert when == "2016-01-01 05:00"
    assert float(value) == pytest.approx(
        float(numbers("Rainf", hour + 5, *CELL)))


def test_a_second_time_needs_no_server_and_no_token(service, tmp_path,
                                                    monkeypatch):
    first, _ = weathered(tmp_path, OVER_NEW_YEAR)
    assert len(asked(service)) == 8     # both years of a variable together
    monkeypatch.delenv("EARTHDATA_TOKEN")
    service.asked, service.busy = [], 10**6
    second, said = weathered(tmp_path, OVER_NEW_YEAR)
    assert service.asked == []
    same_forcing(first.forcing, second.forcing)
    assert first.sources == second.sources
    assert "fetching" not in said


def test_how_much_is_fetched_is_told(service, tmp_path):
    """Every hour from the first one of a year on, 24 bytes for each."""
    said, (row, col) = [], CELL
    nldas2.fetch(moment("2014-12-31T13"), moment("2015-12-31T23"),
                 [CELL, (row, col + 1)], ["Rainf", "Tair"],
                 tmp_path / "cache", said.append)
    assert said == [
        "NLDAS-2: fetching 4 series in 2 cells, about 2 MB, for 2014-12-31 "
        "13:00 UTC to 2015-12-31 23:00 UTC",
        *(f"NLDAS-2: {share}% fetched" for share in (20, 50, 70, 100))]
    size = sum(path.stat().st_size for path in (tmp_path / "cache").glob(
        "nldas2-*/series.csv"))
    assert size == pytest.approx(4 * 24 * 24 * 2 * 365, rel=0.25)


def fetched(tmp_path, first, last):
    """The rain of the cell around the small case, straight from fetch()."""
    found = nldas2.fetch(moment(first), moment(last), [CELL], ["Rainf"],
                         tmp_path / "cache", lambda line: None)["Rainf"]
    return {str(start)[:4]: (str(start), str(end), (
        kept.folder / "series.csv").read_text().splitlines()[1:])
        for start, end, (kept,) in found}


def test_years_come_together_and_are_kept_one_by_one(service, tmp_path,
                                                     monkeypatch):
    monkeypatch.setattr(nldas2, "YEARS", 2)
    service.end = moment("2018-12-31T23")
    found = fetched(tmp_path, "2013-06-01T05", "2016-02-01T07")
    assert [time for *_, time in asked(service)] == [
        "2013-01-01T00:00:00/2014-12-31T23:00:00",
        "2015-01-01T00:00:00/2016-02-01T07:00:00"]
    for year, (first, last, lines) in found.items():
        hours = np.arange(moment(first), moment(last) + STEP)
        assert first == f"{year}-01-01T00"
        assert last == ("2016-02-01T07" if year == "2016"
                        else f"{year}-12-31T23")
        assert [line[:16] for line in lines] == [
            f"{hour}:00".replace("T", " ") for hour in hours.astype(str)]
        assert np.array([float(line[17:]) for line in lines]) == pytest.approx(
            numbers("Rainf", hours.astype(int), *CELL))
    # the record of a year names the answer that it came in
    assert {tuple(json.loads(path.read_text())["server"]["asked_for"])
            for path in (tmp_path / "cache").glob("nldas2-*/record.json")} == {
                ("2013-01-01T00", "2014-12-31T23"),
                ("2015-01-01T00", "2016-02-01T07")}
    # a year that is there comes from the cache, and ends a run of others
    service.asked = []
    again = fetched(tmp_path, "2012-03-01T00", "2017-01-01T00")
    assert [time for *_, time in asked(service)] == [
        "2012-01-01T00:00:00/2012-12-31T23:00:00",
        "2016-01-01T00:00:00/2017-01-01T00:00:00"]
    assert again["2014"] == found["2014"]


def test_no_answer_has_more_than_ten_years(service, tmp_path):
    """NASA's service turns longer ones down."""
    fetched(tmp_path, "1979-01-01T13", "1990-01-01T00")
    assert [time for *_, time in asked(service)] == [
        "1979-01-01T13:00:00/1988-12-31T23:00:00",
        "1989-01-01T00:00:00/1990-01-01T00:00:00"]


def test_four_answers_at_once_and_none_after_a_refusal(service, tmp_path,
                                                       monkeypatch):
    """NASA's service is flooded neither by a wide basin nor by a token that
    it does not take."""
    found, lock, waiting = service.found, threading.Lock(), [0]

    def slow(address, headers):
        with lock:
            waiting.append(waiting[-1] + 1)
        time.sleep(0.02)
        with lock:
            waiting.append(waiting[-1] - 1)
        return found(address, headers)
    service.found = slow
    weathered(tmp_path / "wide", case=wide_case())
    whole = len(asked(service))
    assert whole >= 32 and max(waiting) == 4
    service.asked = []
    monkeypatch.setenv("EARTHDATA_TOKEN", "old")
    with pytest.raises(DownloadError, match="turns the request down"):
        weathered(tmp_path / "late", case=wide_case())
    assert len(asked(service)) <= whole / 2


def test_what_is_kept_does_not_hang_on_how_it_was_asked_for(service,
                                                            tmp_path,
                                                            monkeypatch):
    """The checksum of a year goes into the manifest of the case. The answers
    of the service name the time of the request."""
    one = weathered(tmp_path / "one", OVER_NEW_YEAR)[0].sources
    service.head["Request_time"] = "2027-02-01 10:00:00"
    monkeypatch.setattr(nldas2, "YEARS", 1)
    other = weathered(tmp_path / "other", OVER_NEW_YEAR)[0].sources
    assert {name: source.sha256 for name, source in one.items()} == {
        name: source.sha256 for name, source in other.items()}


def test_a_download_goes_on_where_it_broke_off(service, tmp_path):
    found = service.found

    def answer(address, headers):
        if "Wind_N" in address.query:
            return 500, {}, b""
        return found(address, headers)
    service.found = answer
    with pytest.raises(DownloadError, match="Wind_N.*: 500"):
        weathered(tmp_path)
    service.found, service.asked = found, []
    weathered(tmp_path)
    assert "Wind_N" in {name for name, *_ in asked(service)}
    assert len(asked(service)) < 8


def test_an_answer_that_breaks_off_is_asked_for_again(service, tmp_path):
    weathered(tmp_path / "whole")
    service.asked, service.cut = [], 1      # the map of the heights
    weathered(tmp_path / "map")
    service.asked, found, cut = [], service.found, []

    def answer(address, headers):
        """Cut one short and say nothing of it."""
        status, told, content = found(address, headers)
        if "PSurf" in address.query and not cut:
            cut.append(address)
            content = content[:-120]
        return status, told, content
    service.found = answer
    weathered(tmp_path / "series")
    assert [name for name, *_ in asked(service)].count("PSurf") == 2


def wide_weather(tmp_path):
    """The weather of the wide case, and the rows and columns of its cells."""
    case, _ = weathered(tmp_path, case=wide_case())
    rows, cols = np.array(served(case.forcing))[:, 2:].T
    return nldas2.Weather(
        nldas2.moments(DAY), rows, cols, nldas2.heights(tmp_path / "cache"),
        tmp_path / "cache", lambda line: None), rows, cols


def test_the_weather_of_some_of_the_cells(service, tmp_path):
    """Also in another order than that in which they were fetched."""
    weather, rows, cols = wide_weather(tmp_path)
    for name in "longwave", "precipitation":
        whole = weather.series(name, slice(0, 24), rows, cols)
        assert weather.series(name, slice(0, 24), rows[::-2],
                              cols[::-2]) == pytest.approx(whole[:, ::-2])
        assert np.ptp(whole, axis=1).max() > 0.1


def test_the_rain_of_other_hours(service, tmp_path, monkeypatch):
    """What a correction by the month needs: whole months, which reach beyond
    the period."""
    weather, rows, cols = wide_weather(tmp_path)
    service.asked = []
    first, last = moment("2015-11-30T13"), moment("2016-02-29T12")
    some = rows[::2], cols[::2]
    rain = weather.rain(first, last, *some)
    hours = np.arange(first, last + STEP)
    assert rain.shape == (len(hours), len(some[0]))
    for i, (row, col) in enumerate(zip(*some)):
        assert rain[:, i] == pytest.approx(
            numbers("Rainf", hours.astype(int), row, col))
    assert {name for name, *_ in asked(service)} == {"Rainf"}
    # before its first record there is nothing
    monkeypatch.setattr(nldas2, "YEARS", 1)
    early = weather.rain(moment("1979-01-01T01"), moment("1979-01-02T00"),
                         rows[:1], cols[:1])[:, 0]
    assert np.isnan(early[:12]).all() and np.isfinite(early[12:]).all()
    assert len(early) == 24
    assert early[12] == pytest.approx(numbers("Rainf", moment(
        "1979-01-01T13").astype(int), rows[0], cols[0]))


def test_where_the_weather_came_from(service, tmp_path):
    case, said = weathered(tmp_path, OVER_NEW_YEAR)
    assert case.forcing.sources == (
        "nldas2_2015", "nldas2_2016", "nldas2_heights")
    source = case.sources["nldas2_2016"]
    assert source.title == "NLDAS-2 (NASA): the weather of 2016"
    assert source.version == "2.0" and source.url == nldas2.ADDRESS
    assert "10.5067/THUF4J1RLSYG" in source.licence
    assert len(source.sha256) == 64 and source.retrieved
    assert source.sha256 != case.sources["nldas2_2015"].sha256
    assert case.sources["nldas2_heights"].url == nldas2.HEIGHTS
    assert case.sources["nldas2_heights"].title == (
        "NLDAS-2 (NASA): the mean height of the cells")
    settings = case.forcing.settings
    assert settings["wind_height_m"] == 10
    assert (settings["utc_offset_hours"], settings["stamp"]) == (0, "end")
    assert settings["product"] == "NLDAS-2, File A, version 2.0"
    assert "Rainf" in settings["variables"]["precipitation"]
    assert "start of the hour" in settings["variables"]["longwave"]
    assert "forcing: NLDAS-2, File A, version 2.0, fetched on" in said
    write_case(case, tmp_path / "written")
    again = read_case(tmp_path / "written")
    same(case, again)
    same_forcing(case.forcing, again.forcing)


def test_a_year_that_was_fetched_on_two_days(service, tmp_path):
    """The case has the later one, and the build says both."""
    case, _ = weathered(tmp_path)
    today = case.sources["nldas2_2016"].retrieved
    path = next((tmp_path / "cache").glob("nldas2-*/series.csv")).with_name(
        "record.json")
    path.write_text(path.read_text().replace(today, "2026-12-30"))
    case, said = weathered(tmp_path)
    assert case.sources["nldas2_2016"].retrieved == today
    assert f", fetched on 2026-12-30 to {today} and kept in" in said


@pytest.mark.parametrize("start, said", [
    ("1996-06-30T12", ["before July 1996"]),
    ("2011-12-31T12", ["from 2012 on"]), ("1996-07-01T00", []),
    ("2011-12-31T00", [])])
def test_a_change_in_how_the_rain_is_made_is_told(start, said, service,
                                                  tmp_path):
    start = datetime.fromisoformat(start).replace(tzinfo=UTC)
    _, notes = weathered(tmp_path, Period(start, start + 24 * HOUR, HOUR))
    for text in ("before July 1996", "from 2012 on"):
        assert (f"note: {text} the rain of" in notes) == (text in said)


@pytest.mark.parametrize("start, told", [
    ("2007-11-01T00", False), ("2007-11-01T01", True),
    ("2007-11-20T00", True), ("2008-01-01T11", True),
    ("2008-01-01T12", False)])
def test_rain_on_the_wrong_days_is_told(start, told, service, tmp_path):
    """Two months of 2007, whatever part of them a period has."""
    start = datetime.fromisoformat(start).replace(tzinfo=UTC)
    _, notes = weathered(tmp_path, Period(start, start + 24 * HOUR, HOUR))
    assert ("note: from November 2 to December 31, 2007 the rain of NLDAS-2 "
            "comes four days late" in notes) == told


# ----------------------------- who asks --------------------------------
def everywhere(folder):
    """All that the files of a folder hold, and their names."""
    return b"".join(str(path).encode() + path.read_bytes()
                    for path in folder.rglob("*") if path.is_file())


def test_the_token_is_in_the_head_of_a_request_and_nowhere_else(
        service, tmp_path, capsys):
    path = with_nldas2(tmp_path)
    assert main(["build", str(path)]) == 0
    said = capsys.readouterr()
    assert {(path, signed) for path, signed in service.signed} == {
        ("/heights.nc4", None), ("/timeseries", f"Bearer {TOKEN}")}
    assert not any(TOKEN in path for _, path in service.asked)
    for text in (everywhere(tmp_path), (said.out + said.err).encode()):
        assert len(text) > 1000 and b"NLDAS-2" in text
        for part in TOKEN.split("."):
            assert part.encode() not in text


@pytest.mark.parametrize("token, said", [
    (None, "has no token"), ("", "has no token"), ("  ", "has no token"),
    ('"abc.def"', "is no token"), ("abc def", "is no token"),
    ("abc\ndef", "is no token"), ("abc\x00", None), ("<abc>", "is no token")])
def test_a_build_without_a_token(token, said, service, tmp_path, monkeypatch):
    if said is None:
        with pytest.raises(ValueError):     # the system takes none of these
            monkeypatch.setenv("EARTHDATA_TOKEN", token)
        return
    if token is None:
        monkeypatch.delenv("EARTHDATA_TOKEN")
    else:
        monkeypatch.setenv("EARTHDATA_TOKEN", token)
    with pytest.raises(DownloadError) as exc:
        weathered(tmp_path)
    text = str(exc.value)
    assert said in text and "EARTHDATA_TOKEN" in text
    assert "https://urs.earthdata.nasa.gov" in text and "aorc" in text
    assert "abc" not in text
    assert asked(service) == []


def test_spaces_around_a_token_do_no_harm(service, tmp_path, monkeypatch):
    monkeypatch.setenv("EARTHDATA_TOKEN", f" {TOKEN}\n")
    weathered(tmp_path)
    assert len(asked(service)) == 8


def test_a_token_that_nasa_does_not_take(service, tmp_path, monkeypatch):
    """The message has what the service says, but not the token, which it may
    repeat."""
    bad = TOKEN.replace("good", "late")
    monkeypatch.setenv("EARTHDATA_TOKEN", bad)
    with pytest.raises(DownloadError) as exc:
        weathered(tmp_path)
    text = str(exc.value)
    assert "403" in text and "Bad or missing token" in text
    assert "EARTHDATA_TOKEN" in text and "60 days" in text
    assert "late" not in text and "AbCdEf" not in text
    assert len(asked(service)) == len(set(asked(service)))  # each once
    assert not list((tmp_path / "cache").glob("nldas2-[0-9a-f]*"))


# ----------------------------- what is refused -------------------------
def test_a_period_that_goes_beyond_the_last_record(service, tmp_path):
    """The service gets the newest weeks late and bit by bit. Nothing of such
    an answer is kept, for later it has more."""
    end = datetime(2016, 12, 17, 12, tzinfo=UTC)
    weathered(tmp_path / "whole", Period(end - 24 * HOUR, end, HOUR))
    for start, stop, said in (
            (end - 24 * HOUR, end + HOUR,
             "end at 2016-12-17 12:00 UTC so far, and the period needs them "
             "up to 2016-12-17 13:00 UTC"),
            (end + 365 * 24 * HOUR, end + 366 * 24 * HOUR,
             "has no record from 2017-01-01 00:00 UTC to 2017-12-18 12:00")):
        with pytest.raises(DownloadError) as exc:
            weathered(tmp_path, Period(start, stop, HOUR))
        assert said in str(exc.value) and "End the period" in str(exc.value)
        assert not list((tmp_path / "cache").glob("nldas2-[0-9a-f]*"))


def test_hours_that_the_service_does_not_have_yet(service, tmp_path):
    service.lacks = [moment("2016-01-02T05"), moment("2016-01-02T11")]
    with pytest.raises(DownloadError) as exc:
        weathered(tmp_path)
    assert ("does not have 2 of the hours yet, the first at 2016-01-02 05:00 "
            "UTC") in str(exc.value)
    assert not list((tmp_path / "cache").glob("nldas2-[0-9a-f]*"))
    # where it has the record and no number in it, that is a gap like any
    service.lacks = []
    service.change["LWdown"] = lambda hours, values: np.put(
        values, np.flatnonzero(hours == moment("2016-01-02T05")), -9999)
    with pytest.raises(ForcingError) as exc:
        weathered(tmp_path)
    # the hour that begins there, and no other
    assert "longwave: 1 record missing" in str(exc.value)
    assert "the first at 2016-01-02 05:00 UTC" in str(exc.value)
    case, said = weathered(tmp_path, fill_gaps_up_to=1)
    assert "filled by a straight line in time: longwave" in said


@pytest.mark.parametrize("key, value", [
    ("prod_name", "NLDAS_FORA0125_H.2.1"), ("param_short_name", "Tair_f"),
    ("unit", "degC"), ("undef", "-999"), ("lat", "35.3125"),
    ("lon", "-83.6875"), ("lat", "north")])
def test_an_answer_about_something_else(key, value, service, tmp_path):
    service.head[key] = value
    with pytest.raises(DownloadError) as exc:
        weathered(tmp_path)
    assert "is not laid out as this version of Forktail knows it" in str(
        exc.value)
    assert f"{key},{value}" in str(exc.value)
    assert not list((tmp_path / "cache").glob("nldas2-[0-9a-f]*"))


def page(text):
    return b"<html>NASA is closed today</html>"


def no_number(text):
    return text.replace(b"2016-01-02 05:00,", b"2016-01-02 05:00,nan;")


def no_unit(text):
    return re.sub(rb"unit,.*\n", b"", text)


def twice(text):
    line = re.search(rb"2016-01-02 05:00,.*\n", text)[0]
    return text.replace(line, line * 2)


def other_order(text):
    lines = text.split(b"\n")
    lines[30], lines[31] = lines[31], lines[30]
    return b"\n".join(lines)


@pytest.mark.parametrize("change, said", [
    (page, "NASA is closed"), (no_number, "nan;"), (no_unit, "unit,None"),
    (twice, "in another order"), (other_order, "in another order")])
def test_an_answer_that_is_laid_out_in_another_way(change, said, service,
                                                   tmp_path):
    found = service.found

    def answer(address, headers):
        status, told, content = found(address, headers)
        if address.path == "/timeseries":
            content = change(content)
        return status, told, content
    service.found = answer
    with pytest.raises(DownloadError) as exc:
        weathered(tmp_path)
    assert said in str(exc.value)
    assert not list((tmp_path / "cache").glob("nldas2-[0-9a-f]*"))


def test_time_steps_and_starts_between_the_hours(service, tmp_path):
    half = timedelta(minutes=30)
    for when, said in (
            (Period(DAY.start, DAY.end, half), "longer than the time step"),
            (Period(DAY.start + half, DAY.end + half, HOUR),
             "no interval of the forcing begins at")):
        with pytest.raises(ForcingError, match=said):
            weathered(tmp_path, when)
    assert asked(service) == []


# ----------------------------- the configuration -----------------------
def test_the_section_for_nldas2(tmp_path):
    options = parse_config(changed("forcing", dict(NLDAS2)), tmp_path).forcing
    assert options.form == "nldas2" and options.path is None
    assert (options.stamp, options.utc_offset) == ("end", timedelta(0))
    assert options.wind_height == 10
    assert options.interpolation == "nearest"
    assert (options.missing_in_basin, options.longest_gap,
            options.on_clock_problem) == ("stop", 0, "stop")


@pytest.mark.parametrize("key, value", [
    ("utc_offset_hours", 0), ("stamp", "end"), ("wind_height_m", 10),
    ("path", "met.nc"), ("crs", "EPSG:4326"), ("variables", {}),
    ("elevation", "HGT"), ("stations", []), ("columns", []),
    ("header_lines", 1)])
def test_what_nldas2_says_itself_is_not_asked_of_the_user(key, value,
                                                          tmp_path):
    found = problems(changed("forcing", {**NLDAS2, key: value}), tmp_path)
    assert f"forcing.{key}: is not used with form: nldas2" in found


def test_a_token_in_the_configuration_is_no_key(tmp_path):
    """It would end up in a file, and files are shared."""
    found, = problems(changed("forcing", {**NLDAS2, "token": "abc"}),
                      tmp_path)
    assert found.startswith("forcing.token: unknown key")


def test_a_period_before_nldas2_is_found_early(tmp_path):
    data = changed("forcing", dict(NLDAS2))
    data["period"] = {**data["period"], "start": "1979-01-01",
                      "end": "1980-01-01"}
    assert problems(data, tmp_path) == [
        "period.start: NLDAS-2 begins at 1979-01-01 13:00 UTC, after the "
        "period does, at 1979-01-01 00:00 UTC"]


def with_nldas2(tmp_path, **more):
    """The configuration of Camp Branch with the weather of NLDAS-2."""
    path = configuration(tmp_path)
    data = yaml.safe_load(path.read_text())
    data["forcing"] = {**NLDAS2, **more}
    data["period"] = {"start": "2016-01-02", "end": "2016-01-03",
                      "timestep_minutes": 60}
    path.write_text(yaml.safe_dump(data))
    return path


def test_build_from_nldas2(service, tmp_path, capsys, monkeypatch):
    path = with_nldas2(tmp_path)
    monkeypatch.delenv("EARTHDATA_TOKEN")
    assert main(["validate", str(path)]) == 0
    assert f"forcing    nldas2, kept in {tmp_path / 'cache'}" in (
        capsys.readouterr().out)
    assert service.asked == []
    # who has no token hears of it, and no case is written
    assert main(["build", str(path)]) == 1
    assert "EARTHDATA_TOKEN has no token" in capsys.readouterr().err
    assert not (tmp_path / "out" / "standard_case").exists()
    monkeypatch.setenv("EARTHDATA_TOKEN", TOKEN)
    assert main(["build", str(path)]) == 0
    out = capsys.readouterr().out
    assert "1 cell of NLDAS-2 serves the basin" in out
    assert (tmp_path / "out" / "build.txt").read_text() == out
    folder = tmp_path / "out" / "standard_case"
    monkeypatch.delenv("EARTHDATA_TOKEN")
    service.asked, service.busy = [], 10**6
    data = yaml.safe_load(path.read_text())
    data["case"]["output_dir"] = str(tmp_path / "again")
    path.write_text(yaml.safe_dump(data))
    assert main(["build", str(path)]) == 0
    assert service.asked == []
    again = tmp_path / "again" / "standard_case"
    for name in ("terrain.nc", "forcing.nc"):
        assert (folder / name).read_bytes() == (again / name).read_bytes()
    same_forcing(read_case(folder).forcing, read_case(again).forcing)


@pytest.mark.parametrize("token", [TOKEN, "short.one"])
@pytest.mark.parametrize("code, says, heard", [
    (200, '{{"message": "no data for {0}"}}', "Generate Token"),
    (200, "<!DOCTYPE html>\n<title>Earthdata Login</title>",
     "Generate Token"),
    (200, "prod_name,{0}\nTimestamp (UTC),Data\n", "is not laid out as"),
    (403, "not taken: {0}", "Generate Token")])
def test_an_answer_that_repeats_the_token(code, says, heard, token, service,
                                          tmp_path, monkeypatch):
    """Whatever comes back, the token is in no message."""
    monkeypatch.setenv("EARTHDATA_TOKEN", token)
    found = service.found

    def answer(address, headers):
        if address.path != "/timeseries":
            return found(address, headers)
        return code, {}, says.format(headers["Authorization"]).encode()
    service.found = answer
    with pytest.raises(DownloadError) as raised:
        weathered(tmp_path)
    assert heard in str(raised.value)
    assert token not in str(raised.value)


@pytest.mark.parametrize("name", NAMES)
def test_the_checksum_of_a_year_covers_every_variable(name, service,
                                                      tmp_path):
    first, _ = weathered(tmp_path / "first")

    def more(hours, values):
        values[-1] *= 1.01
        values[-1] += 0.01
    service.change[name] = more
    second, _ = weathered(tmp_path / "second")
    assert (first.sources["nldas2_2016"].sha256
            != second.sources["nldas2_2016"].sha256)


def test_the_rain_is_brought_to_the_months_of_prism(service, tmp_path,
                                                    monkeypatch):
    """PRISM has more to the east, and each cell of NLDAS-2 takes the mean of
    that over the cells of the basin in it."""
    sums = 50.0 + np.arange(50)
    month_map(tmp_path / "prism", "201601", sums)
    with Server(tmp_path / "prism") as running:
        monkeypatch.setattr(prism, "ADDRESS", running.address.rstrip("/"))
        case, said = weathered(tmp_path, case=wide_case(),
                               monthly_precipitation="prism")
    plain, _ = weathered(tmp_path, case=wide_case())
    hours = np.arange(moment("2015-12-31T13"), moment("2016-01-31T12") + STEP)
    x, y = case.grid.centres(*np.nonzero(
        case.fields["basin_mask"].values == 1))
    lon, lat = Transformer.from_crs(case.grid.crs, 4269, always_xy=True
                                    ).transform(x, y)
    wanted = {}
    for east, north in zip(lon, lat):   # of a cell of the basin
        cell = round((north - 25.0625) * 8), round((east + 124.9375) * 8)
        wanted.setdefault(cell, []).append(
            sums[round(east * 120) - LEFT])
    assert len(wanted) > 1 and len(set(map(np.mean, wanted.values()))) > 1
    for i, j, row, col in served(case.forcing):
        month = numbers("Rainf", hours.astype(int), row, col).sum()
        for name in FORCING_VALUES:
            times = np.mean(wanted[row, col]) / month \
                if name == "precipitation" else 1
            assert case.forcing.values[name][:, i, j] == pytest.approx(
                plain.forcing.values[name][:, i, j] * times, rel=1e-5)
    assert "brought to the monthly sums of PRISM" in said
    assert case.forcing.sources == (*plain.forcing.sources, "prism_2016")
