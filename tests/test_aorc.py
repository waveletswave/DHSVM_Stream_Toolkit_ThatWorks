"""AORC: what an hour of the case is made of, which pieces are fetched, and
what is refused. A server on this computer stands in for the bucket."""

import json
import re
from dataclasses import replace
from datetime import datetime, timedelta, timezone

import netCDF4
import numpy as np
import pytest
import rasterio
import yaml
import zstandard
from pyproj import Transformer
from rasterio.transform import from_origin
from test_config import changed, problems
from test_downloads import Server
from test_forcing import average, same_forcing, sun
from test_routing import configuration
from test_standard_case import case as small_case
from test_standard_case import same
from test_prism import write_map
from test_threedep import camp_branch_tile

from forktail import aorc, downloads, prism, threedep
from forktail.cli import main
from forktail.config import Period, parse_config
from forktail.downloads import DownloadError
from forktail.forcing import ForcingError, add_forcing
from forktail.standard_case import FORCING_VALUES, read_case, write_case
from forktail.sun import curve_of_the_sun, sky_radiation
from forktail.terrain import InputError

UTC = timezone.utc
HOUR = timedelta(hours=1)
PIECE = (144, 128, 256)         # hours, rows, columns
NONE = -32767
HOURS = {1979: 8016, 2015: 8760, 2016: 8784}
SCALE = {"TMP_2maboveground": 0.1, "SPFH_2maboveground": 1e-4,
         "PRES_surface": 10.0, "UGRD_10maboveground": 0.1,
         "VGRD_10maboveground": 0.1, "DSWRF_surface": 0.1,
         "DLWRF_surface": 0.1, "APCP_surface": 0.1}
UNITS = {"TMP_2maboveground": "K", "SPFH_2maboveground": "kg/kg",
         "PRES_surface": "Pa", "UGRD_10maboveground": "m/s",
         "VGRD_10maboveground": "m/s", "DSWRF_surface": "W/m^2",
         "DLWRF_surface": "W/m^2", "APCP_surface": "kg/m^2"}
# The cells around the small case and Camp Branch, in the block 14, 21 of
# the store. The others have no value in the pieces made here.
BLOCK = (14, 21)
ROWS, COLS = np.arange(1808, 1840), np.arange(5552, 5600)
AORC = {"form": "aorc"}
NEW_YEAR = datetime(2016, 1, 1, tzinfo=UTC)
DAY = Period(NEW_YEAR + 24 * HOUR, NEW_YEAR + 48 * HOUR, HOUR)
OVER_NEW_YEAR = Period(NEW_YEAR - 12 * HOUR, NEW_YEAR + 12 * HOUR, HOUR)


# ----------------------------- the bucket ------------------------------
def since_1970(moment):
    return int(moment.timestamp()) // 3600


def place(row, col):
    """The centre of a cell of AORC, in degrees north and east."""
    return 20 + np.asarray(row) / 120, -130 + np.asarray(col) / 120


def counts(name, hour, row, col):
    """The whole numbers of the made-up store. Each depends on the hour, as
    counted from 1970, and on the cell, so that one from another hour or
    another cell shows."""
    hour, row, col = np.asarray(hour), np.asarray(row), np.asarray(col)
    if name == "DSWRF_surface":
        # 0.7 of the radiation at the top of the atmosphere at the moment
        lat, lon = place(row, col)
        moments = np.asarray(hour, "datetime64[h]").astype("datetime64[s]")
        shape = np.broadcast_shapes(hour.shape, row.shape, col.shape)
        height, distance = sun(np.broadcast_to(moments, shape),
                               np.broadcast_to(lat, shape),
                               np.broadcast_to(lon, shape))
        return np.floor(7 * 1361 * distance * height)
    return np.asarray({
        "TMP_2maboveground": 2800 + hour * 7 % 97 + (row * 5 + col * 3) % 31,
        "SPFH_2maboveground": 48 + hour % 11 + (row + col) % 5,
        "PRES_surface": 9200 + hour % 13 + (row * 3 + col) % 17,
        "UGRD_10maboveground": 20 + hour % 9 + row % 5,
        "VGRD_10maboveground": -30 + hour * 2 % 17 - col % 3,
        "DLWRF_surface": 3000 + hour * 11 % 101 + (row + 2 * col) % 19,
        "APCP_surface": np.where(hour % 5 == 0,
                                 10 + (row * 7 + col * 11) % 23, 0)}[name])


def packed(values):
    return zstandard.ZstdCompressor(level=1).compress(values.tobytes())


def first_hour(year):
    """The first record of the store of a year, in hours since 1970."""
    return since_1970(datetime(year, 2 if year == 1979 else 1, 1,
                               tzinfo=UTC))


def write_piece(folder, year, name, number, change=None, cols=COLS):
    """Write the piece ``number`` of the hours of a variable; ``change`` gets
    the numbers of the cells that have one, as (hour, row, column)."""
    first = first_hour(year) + 144 * number
    count = min(144, HOURS[year] - 144 * number)
    around = counts(name, first + np.arange(count)[:, None, None],
                    ROWS[:, None], cols)
    around = np.broadcast_to(around, (count, len(ROWS), len(cols))).astype(
        "<i2")
    if change is not None:
        change(around)
    values = np.full(PIECE, NONE, "<i2")
    col = cols[0] // 256
    values[:count, ROWS[0] - 1792:ROWS[-1] - 1791,
           cols - 256 * col] = around
    path = folder / f"{year}.zarr" / name / f"{number}.14.{col}"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.unlink(missing_ok=True)        # it may be a link
    path.write_bytes(packed(values))


def write_store(folder, year, numbers, old=False):
    """Write the store of a year with some of its pieces. The stores of 1979
    to 2009 are laid out a little differently than those written later."""
    store = folder / f"{year}.zarr"
    axes = {"time": (HOURS[year], 744 if old else 144),
            "latitude": (4201, 4201 if old else 128),
            "longitude": (8401, 8401 if old else 256)}
    values = {
        "time": 3600.0 * (first_hour(year) + np.arange(HOURS[year])),
        "latitude": np.round(20 + 0.008333 * np.arange(4201), 6),
        "longitude": np.round(-130 + 0.008333 * np.arange(8401), 6)}
    coder = {"id": "zstd", "level": 9} if old else {
        "checksum": False, "id": "zstd", "level": 3}
    metadata = {".zattrs": {}, ".zgroup": {"zarr_format": 2}}
    for name in SCALE:
        metadata[f"{name}/.zarray"] = {
            "chunks": list(PIECE), "compressor": coder, "dtype": "<i2",
            "fill_value": NONE if old else None, "filters": None,
            "order": "C", "shape": [HOURS[year], 4201, 8401],
            "zarr_format": 2, **({} if old else {"dimension_separator": "."})}
        metadata[f"{name}/.zattrs"] = {
            "_ARRAY_DIMENSIONS": ["time", "latitude", "longitude"],
            "aorc_version": "v1.1", "crs": "EPSG:4326",
            "missing_value": NONE, "scale_factor": float(np.float32(
                SCALE[name])), "units": UNITS[name],
            **({} if old else {"_FillValue": NONE})}
    for name, (length, size) in axes.items():
        metadata[f"{name}/.zarray"] = {
            "chunks": [size], "compressor": coder, "dtype": "<f8",
            "fill_value": -32767.0 if old else None, "filters": None,
            "order": "C", "shape": [length], "zarr_format": 2}
        metadata[f"{name}/.zattrs"] = {
            "_ARRAY_DIMENSIONS": [name], "units": {
                "time": "seconds since 1970-01-01",
                "latitude": "degrees_north",
                "longitude": "degrees_east"}[name]}
        (store / name).mkdir(parents=True, exist_ok=True)
        for number in range(-(-length // size)):
            part = np.full(size, -32767.0)
            some = values[name][number * size:(number + 1) * size]
            part[:len(some)] = some
            (store / name / str(number)).write_bytes(packed(part))
    (store / ".zmetadata").write_text(json.dumps(
        {"metadata": metadata, "zarr_consolidated_format": 1}))
    for name in SCALE:
        for number in numbers:
            write_piece(folder, year, name, number)


@pytest.fixture(scope="module")
def made(tmp_path_factory):
    """The end of 2015 and the start of 2016, as the bucket has them."""
    folder = tmp_path_factory.mktemp("bucket")
    write_store(folder, 2015, [60], old=True)
    write_store(folder, 2016, [0])
    return folder


@pytest.fixture
def server(made, monkeypatch):
    monkeypatch.setattr(downloads, "WAIT", 0)
    with Server(made) as running:
        monkeypatch.setattr(aorc, "ADDRESS", running.address.rstrip("/"))
        yield running


@pytest.fixture
def own(made, server, tmp_path):
    """The folder of a server whose files a test may change."""
    folder = tmp_path / "bucket"
    for path in made.rglob("*"):
        if path.is_file():
            copy = folder / path.relative_to(made)
            copy.parent.mkdir(parents=True, exist_ok=True)
            copy.hardlink_to(path)
    server.folder = folder
    return folder


def rewritten(path, change):
    """Change a JSON file that may be a link."""
    said = json.loads(path.read_text())
    change(said)
    path.unlink()
    path.write_text(json.dumps(said))


def write_dem(path, size=30, cells=200, height=None, steep=1):
    """A DEM of 6 km around the small case, a slope: its mean over an area
    is the elevation in the middle of it."""
    west, north = 266633 - size * cells / 2, 3896366 + size * cells / 2
    x = west + size * (np.arange(cells) + 0.5)
    y = north - size * (np.arange(cells) + 0.5)
    values = np.broadcast_to(700 + steep * (
        (x - west) / 20 + (north - y)[:, None] / 40), (cells, cells))
    if height is not None:
        values = np.full_like(values, height)
    with rasterio.open(path, "w", driver="GTiff", count=1, dtype="float32",
                       width=cells, height=cells, crs="EPSG:32617",
                       transform=from_origin(west, north, size, size),
                       nodata=-9999) as out:
        out.write(values.astype("float32"), 1)
    return path


def weathered(tmp_path, when=DAY, most=None, dem=None, case=None, **more):
    """The small case with the weather of AORC, and what is said."""
    case, said = case or small_case(), []
    tmp_path.mkdir(exist_ok=True)
    if dem is None:
        dem = write_dem(tmp_path / "dem.tif")
    options = parse_config(changed("forcing", {**AORC, **more}),
                           tmp_path).forcing
    notes = add_forcing(case, options, when, most, dem=dem,
                        cache=tmp_path / "cache", say=said.append)
    return case, "\n".join(said + notes)


def asked(server):
    """The pieces of the variables that the server was asked for."""
    return sorted(path for _, path in server.asked
                  if path.split("/")[2] in SCALE)


# ----------------------------- the hours -------------------------------
def expected(name, hour, row, col):
    """What the hour that starts at ``hour`` holds, from the numbers at its
    two ends."""
    ends = [{key: counts(key, h, row, col) * SCALE[key] for key in SCALE}
            for h in (hour, hour + 1)]
    if name == "precipitation":
        return ends[1]["APCP_surface"]

    def humidity(at):
        q, p, t = (at["SPFH_2maboveground"], at["PRES_surface"],
                   at["TMP_2maboveground"] - 273.15)
        vapour = q * p / (0.62198 + 0.37802 * q)
        return min(100, 100 * vapour / (
            611.2 * np.exp(17.62 * t / (243.12 + t))))
    made = {"air_temperature": lambda at: at["TMP_2maboveground"] - 273.15,
            "wind_speed": lambda at: np.hypot(at["UGRD_10maboveground"],
                                              at["VGRD_10maboveground"]),
            "relative_humidity": humidity,
            "shortwave": lambda at: at["DSWRF_surface"],
            "longwave": lambda at: at["DLWRF_surface"]}[name]
    mean = (made(ends[0]) + made(ends[1])) / 2
    if name != "shortwave" or not mean:
        return mean
    # as the sun goes between the two moments, by adding up
    lat, lon = place(row, col)
    start = np.array([hour], "datetime64[h]").astype("datetime64[s]")
    both = np.r_[start, start + np.timedelta64(3600, "s")]

    def height(moments):
        return sun(moments, lat, lon)[0]
    return mean * average(height, start, HOUR, parts=3600)[0] / height(
        both).mean()


@pytest.mark.parametrize("when", [DAY, OVER_NEW_YEAR])
def test_an_hour_holds_what_aorc_says_at_its_two_ends(when, server,
                                                      tmp_path):
    case, said = weathered(tmp_path, when)
    forcing = case.forcing
    assert (forcing.form, forcing.start, forcing.step) == (
        "grid", when.start, HOUR)
    lit = 0
    for i, j in zip(*np.nonzero(forcing.needed)):
        row = round((forcing.y[i] - 20) * 120)
        col = round((forcing.x[j] + 130) * 120)
        for hour in range(24):
            for name in FORCING_VALUES:
                found = forcing.values[name][hour, i, j]
                wanted = expected(name, since_1970(when.start) + hour, row,
                                  col)
                assert found == pytest.approx(
                    wanted, abs=0.6 if name == "shortwave" else 2e-3), (
                        name, hour)
            lit += forcing.values["shortwave"][hour, i, j] > 10
    assert lit >= 8         # and it was day
    # the warmest hour and the sky are looked at for every source
    assert "0.0% of the records with shortwave" in said


def test_an_hour_of_rain_is_the_one_before_its_stamp(own, tmp_path):
    def one_hour(around):       # the stamp 2016-01-02 07:00
        around[:] = 0
        around[31] = 125
    (own / "2016.zarr" / "APCP_surface" / "0.14.21").unlink()
    write_piece(own, 2016, "APCP_surface", 0, one_hour)
    case, _ = weathered(tmp_path)
    rain = case.forcing.points(case.grid.crs).values["precipitation"]
    assert rain[6] == pytest.approx(12.5) and rain.sum() == rain[6].sum()


def test_an_hour_before_sunrise_is_dark(own, tmp_path):
    """AORC has some light at 12:00, 40 minutes before the sun rises. The hour
    that ends there has none, as it would have next to none if the sun rose a
    second before its end."""
    def early(around):          # the stamp 2016-01-02 12:00
        assert (around[36] == 0).all()
        around[36] = 30
    write_piece(own, 2016, "DSWRF_surface", 0, early)
    case, _ = weathered(tmp_path)
    light = case.forcing.points(case.grid.crs).values["shortwave"]
    assert (light[:12] == 0).all() and (light[12] > 0).all()


def test_the_cells_are_those_of_the_true_grid(server, tmp_path):
    """The axes of the store count in steps of 0.008333 degrees, which is a
    hundred metres and more short of the 30 arc seconds by then."""
    case, _ = weathered(tmp_path)
    forcing = case.forcing
    for values, first in ((forcing.y, 20), (forcing.x, -130)):
        cells = (values - first) * 120
        assert cells == pytest.approx(np.round(cells), abs=1e-6)
    assert forcing.crs.to_epsg() == 4326
    # each cell of the basin has the nearest cell of AORC
    grid = case.grid
    rows, cols = np.nonzero(case.fields["basin_mask"].values == 1)
    x, y = grid.centres(rows, cols)
    to_metres = Transformer.from_crs(4326, grid.crs, always_xy=True)
    lat, lon = place(ROWS[:, None], COLS)
    cx, cy = to_metres.transform(*np.broadcast_arrays(lon, lat))
    nearest = {np.hypot(cx - a, cy - b).argmin() for a, b in zip(x, y)}
    wanted = {(int(ROWS[n // len(COLS)]), int(COLS[n % len(COLS)]))
              for n in nearest}
    assert {(round((forcing.y[i] - 20) * 120),
             round((forcing.x[j] + 130) * 120))
            for i, j in zip(*np.nonzero(forcing.needed))} == wanted


def test_a_basin_on_the_border_of_two_pieces(own, server, tmp_path):
    """The columns from 5632 on are in the next piece."""
    for name in SCALE:
        for cols in (np.arange(5600, 5632), np.arange(5632, 5664)):
            write_piece(own, 2016, name, 0, cols=cols)
    case = small_case()
    east, _ = Transformer.from_crs(4326, 32617, always_xy=True).transform(
        place(0, 5631.5)[1], 35.18)
    case.grid = replace(case.grid, west=east - 1500, dx=1000.0, dy=1000.0)
    dem = tmp_path / "dem.tif"
    with rasterio.open(dem, "w", driver="GTiff", count=1, dtype="float32",
                       width=20, height=20, crs="EPSG:32617",
                       transform=from_origin(east - 1e4, 3906366, 1000, 1000)
                       ) as out:
        out.write(np.full((20, 20), 800, "float32"), 1)
    case, said = weathered(tmp_path, case=case, dem=dem)
    assert "16 files" in said
    forcing = case.forcing
    cols = np.rint((forcing.x + 130) * 120).astype(int)
    rows = np.rint((forcing.y - 20) * 120).astype(int)
    served = [(i, j) for i, j in zip(*np.nonzero(forcing.needed))]
    assert min(cols[j] for _, j in served) < 5632 <= max(
        cols[j] for _, j in served)
    for i, j in served:
        assert forcing.values["precipitation"][:, i, j] == pytest.approx(
            0.1 * counts("APCP_surface", since_1970(DAY.start) + 1
                         + np.arange(24), rows[i], cols[j]))


def test_air_above_saturation_counts_as_saturated(own, tmp_path):
    def wet(around):
        around[30:36] = 200         # 0.02, and 0.015 fill air of 20 degC
    write_piece(own, 2016, "SPFH_2maboveground", 0, wet)
    case, said = weathered(tmp_path)
    found = case.forcing.points(case.grid.crs).values["relative_humidity"]
    assert found.max() == 100 and (found[6:11] == 100).all()
    assert "of the humidity of AORC lies above saturation" in said
    assert "it counts as 100%" in said


def test_the_sun_between_two_moments():
    """An hour with sunrise in it holds what the sun gives in its lit part,
    not half of what it gives at the end."""
    lat, lon = np.array([35.18]), np.array([-83.56])
    start = np.datetime64("2016-01-02T00:00:00", "s")
    starts = start + np.arange(24) * np.timedelta64(3600, "s")
    share = curve_of_the_sun(starts, HOUR, lat, lon)[:, 0]
    second = timedelta(seconds=2)
    at = sky_radiation(np.append(starts, starts[-1] + np.timedelta64(
        3600, "s")) - np.timedelta64(1, "s"), second, lat, lon)[:, 0]
    whole = sky_radiation(starts, HOUR, lat, lon)[:, 0]
    # the ends have here a place of the sun of their own, half an hour away
    assert share * (at[1:] + at[:-1]) / 2 == pytest.approx(whole, abs=0.05)
    night = (at[1:] == 0) & (at[:-1] == 0)
    assert night.sum() > 10 and (share[night] == 0).all()
    rises = (at[1:] > 0) & (at[:-1] == 0)
    assert rises.sum() == 1 and 0 < share[rises][0] < 1
    noon = at[1:].argmax()
    assert 1 < share[noon] < 1.01


def test_an_hour_that_ends_at_sunrise_does_not_blow_up():
    """In one of these places the sun rises within a second of 15:00. An hour
    has never much more than the mean of its two ends: 4% at 49 N, in
    December."""
    lons = -121 + np.arange(1200) / 1200
    share = curve_of_the_sun(np.array(["2017-11-05T14"], "datetime64[h]"),
                             HOUR, np.full(1200, 48.0), lons)[0]
    night = share == 0
    assert 10 < night.sum() < 1190 and share[~night].max() < 0.1
    december = np.arange("2017-12-21", "2017-12-22", dtype="datetime64[h]")
    share = curve_of_the_sun(december, HOUR, np.full(1200, 49.0), lons)
    assert 1.03 < share.max() < 1.04


# ----------------------------- the elevation ---------------------------
def test_the_elevation_of_a_cell_is_that_of_the_dem(server, tmp_path):
    case, said = weathered(tmp_path)
    forcing = case.forcing
    lon, lat = np.meshgrid(forcing.x, forcing.y)
    x, y = Transformer.from_crs(4326, 32617, always_xy=True).transform(
        lon, lat)
    west, north = 266633 - 3000, 3896366 + 3000
    # a cell of AORC spans 38 m of the slope from west to east
    assert forcing.elevation == pytest.approx(
        700 + (x - west) / 20 + (north - y) / 40, abs=0.3)
    assert "AORC names no elevation" in said
    assert "cells of AORC only in part" not in said


def test_a_dem_that_ends_at_the_basin_is_told(server, tmp_path):
    dem = write_dem(tmp_path / "dem.tif", cells=12)
    case, said = weathered(tmp_path, dem=dem)
    assert "cells of AORC only in part" in said
    needed = case.forcing.needed
    assert np.isfinite(case.forcing.elevation[needed]).all()


def with_border(path, value, wide=95, declared=None, land=0):
    """The DEM of the tests, ``land`` m higher, with ``value`` in its
    ``wide`` columns farthest west. The small case begins at column 100, so
    its cells of AORC reach into them."""
    with rasterio.open(write_dem(path)) as src:
        values, profile = src.read(1) + land, src.profile
    values[:, :wide] = value
    with rasterio.open(path, "w", **{**profile, "nodata": declared}) as out:
        out.write(values, 1)
    return path


def test_impossible_elevations_beside_the_basin_stop_the_build(server,
                                                               tmp_path):
    """A cell of AORC reaches beyond the basin, where nobody else looks at
    the DEM. Values that stand for missing data there, which the file does not
    declare, moved the height of the cell by hundreds of metres."""
    dem = with_border(tmp_path / "dem.tif", -9999)
    with pytest.raises(InputError) as said:
        weathered(tmp_path, dem=dem)
    text = str(said.value)
    assert text.startswith(f"{dem}: ")
    assert "-9999" in text and "cannot be metres" in text
    assert "declare its value for missing data" in text
    # and before anything is fetched
    assert asked(server) == []
    # a height in the wrong unit
    dem = with_border(tmp_path / "feet.tif", 9500)
    with pytest.raises(InputError, match="feet.tif: .* 9500.* cannot be met"):
        weathered(tmp_path, dem=dem)
    # where the file declares it, the cell has the mean of the rest
    dem = with_border(tmp_path / "declared.tif", -9999, declared=-9999)
    case, said = weathered(tmp_path, dem=dem)
    assert "cells of AORC only in part" in said
    needed, heights = case.forcing.needed, case.forcing.elevation
    assert needed.any() and heights[needed].min() > 700


def test_the_dem_under_a_cell_that_takes_over(own, server, tmp_path):
    """Where a cell of AORC has no data its nearest neighbour serves, and
    the DEM under that one is looked at as well."""
    case, _ = weathered(tmp_path)
    used = (case.forcing.y[case.forcing.needed.any(axis=1)] - 20) * 120
    with rasterio.open(write_dem(tmp_path / "dem.tif")) as src:
        values, profile = src.read(1), src.profile
        lat, _ = Transformer.from_crs(src.crs, 4326).transform(*src.xy(
            *(v.ravel() for v in np.indices(values.shape))))
    # only the rows of AORC in use, and a cell of the DEM on either side
    apart = np.abs((lat - 20) * 120 - used[:, None]).min(axis=0)
    values[apart.reshape(values.shape) > 0.55] = -9999
    dem = tmp_path / "strip.tif"
    with rasterio.open(dem, "w", **{**profile, "nodata": None}) as out:
        out.write(values, 1)
    weathered(tmp_path, dem=dem)

    def sea(around):
        around[:, np.round(used).astype(int) - ROWS[0]] = NONE
    for name in SCALE:
        write_piece(own, 2016, name, 0, sea)
    with pytest.raises(InputError, match="-9999, which cannot be metres"):
        weathered(tmp_path / "sea", dem=dem, missing_in_basin="nearest")


def test_impossible_elevations_farther_away_are_no_matter(server, tmp_path):
    case, _ = weathered(tmp_path)
    dem = with_border(tmp_path / "far.tif", -9999, wide=10)
    other, _ = weathered(tmp_path, dem=dem)
    needed = case.forcing.needed
    assert (other.forcing.needed == needed).all()
    assert (other.forcing.elevation[needed]
            == case.forcing.elevation[needed]).all()


def test_zeros_amid_high_land_are_no_elevations(server, tmp_path):
    """A DEM that was moved to another grid often has 0 at its edges where
    it has no data, and does not say so."""
    dem = with_border(tmp_path / "zeros.tif", 0)
    case, said = weathered(tmp_path, dem=dem)
    note, = (line for line in said.splitlines() if "exactly 0 m" in line)
    assert note.startswith(f"note: {dem}: ")
    assert "value for missing data that the file does not declare" in note
    # they do not count, as if the file declared them
    declared, said = weathered(tmp_path, dem=with_border(
        tmp_path / "declared.tif", 0, declared=0))
    assert "exactly 0 m" not in said
    needed, heights = case.forcing.needed, case.forcing.elevation
    assert (heights[needed] == declared.forcing.elevation[needed]).all()
    assert heights[needed].min() > 700


def test_zeros_beside_low_land_are_the_sea(server, tmp_path):
    dem = with_border(tmp_path / "coast.tif", 0, land=-850)
    case, said = weathered(tmp_path, dem=dem)
    assert "exactly 0 m" not in said
    declared, _ = weathered(tmp_path, dem=with_border(
        tmp_path / "declared.tif", 0, declared=0, land=-850))
    needed, heights = case.forcing.needed, case.forcing.elevation
    land = declared.forcing.elevation[needed]
    assert 0 < land.min() and land.max() < 100
    # the mean of land and sea
    assert (heights[needed] < land - 1).any()


def pressed(own, height):
    """Give the first piece of 2016 the pressure of a terrain, ``height`` of
    each (row, column) in m, in air of 285 K."""
    def change(around):
        level = 101325 * np.exp(-9.80665 * height / (287.05 * 285))
        hour = np.arange(len(around)) % 24
        around[:] = np.rint(level / 10 + 3 * hour[:, None, None])
    write_piece(own, 2016, "PRES_surface", 0, change)


def test_a_smoother_terrain_than_that_of_the_dem_is_told(own, tmp_path):
    """From 2016 on AORC comes from a coarser grid than its own. The pressure
    shows which terrain its temperature is for."""
    dem = write_dem(tmp_path / "steep.tif", size=60, steep=6)
    lat, lon = place(ROWS[:, None], COLS)
    x, y = Transformer.from_crs(4326, 32617, always_xy=True).transform(
        *np.broadcast_arrays(lon, lat))
    land = 700 + 6 * ((x - 260633) / 20 + (3902366 - y) / 40)

    def built(name):
        case = small_case()
        case.grid = replace(case.grid, dx=1000.0, dy=1000.0)
        return weathered(tmp_path / name, case=case, dem=dem)
    pressed(own, land)
    case, said = built("land")
    assert "terrain of AORC" not in said
    needed, heights = case.forcing.needed, case.forcing.elevation
    assert needed.sum() > 8
    # a terrain with a third of the relief
    pressed(own, 2000 + (land - 2000) / 3)
    case, said = built("smooth")
    away = heights[needed] * 2 / 3
    away -= away.mean()
    found = re.search(r"terrain of AORC is not that of the DEM: .* by (\d+) m "
                      r"\(standard deviation\), up to (\d+) m", said)
    assert [float(v) for v in found.groups()] == pytest.approx(
        [away.std(), np.abs(away).max()], rel=0.05)
    assert (case.forcing.elevation[needed] == heights[needed]).all()


# ----------------------------- the download ----------------------------
def test_only_the_pieces_of_the_period_are_fetched(server, tmp_path):
    _, said = weathered(tmp_path)
    assert asked(server) == sorted(
        f"/2016.zarr/{name}/0.14.21" for name in SCALE)
    assert "8 files" in said and "MB" in said
    kept, = (tmp_path / "cache").iterdir()
    record = json.loads((kept / "record.json").read_text())
    assert record["request"] == {
        "product": "aorc", "address": aorc.ADDRESS, "version": "v1.1",
        "year": 2016, "hours": [0, 144], "rows": [1808, 1840],
        "columns": [5568, 5584], "variables": sorted(SCALE)}
    told = record["server"]["APCP_surface/0.14.21"]
    assert len(told["md5"]) == 32 and told["bytes"] > 0
    # what is kept can be read with any program
    with netCDF4.Dataset(kept / "aorc.nc") as nc:
        assert nc["TMP_2maboveground"].dimensions == (
            "time", "latitude", "longitude")
        assert nc["TMP_2maboveground"].units == "K"
        assert nc["TMP_2maboveground"][5, 3, 2] == pytest.approx(
            0.1 * counts("TMP_2maboveground", first_hour(2016) + 5, 1811,
                         5570))
        assert nc["time"].units == "hours since 1970-01-01 00:00:00"
        assert nc["latitude"][0] == pytest.approx(20 + 1808 / 120)


def test_a_second_time_needs_no_server(server, tmp_path):
    first, _ = weathered(tmp_path, OVER_NEW_YEAR)
    assert len(asked(server)) == 16
    server.asked, server.busy = [], 10**6
    second, said = weathered(tmp_path, OVER_NEW_YEAR)
    assert server.asked == []
    same_forcing(first.forcing, second.forcing)
    assert first.sources == second.sources
    assert "files" not in said
    # nor does a part of the same hours
    weathered(tmp_path, Period(NEW_YEAR, NEW_YEAR + 5 * HOUR, HOUR))
    assert server.asked == []


def test_a_year_ends_with_the_first_hour_of_the_next(server, tmp_path):
    weathered(tmp_path, Period(NEW_YEAR - 6 * HOUR, NEW_YEAR, HOUR))
    assert {path.split("/")[1] for path in asked(server)} == {
        "2015.zarr", "2016.zarr"}


def test_where_the_weather_came_from(server, tmp_path):
    case, said = weathered(tmp_path, OVER_NEW_YEAR)
    assert case.forcing.sources == ("aorc_2015", "aorc_2016")
    source = case.sources["aorc_2016"]
    assert source.title == "AORC (NOAA): the weather of 2016"
    assert source.version == "v1.1"
    assert source.url == f"{aorc.ADDRESS}/2016.zarr"
    assert len(source.sha256) == 64 and source.retrieved
    settings = case.forcing.settings
    assert settings["wind_height_m"] == 10
    assert (settings["utc_offset_hours"], settings["stamp"]) == (0, "end")
    assert settings["product"] == "AORC v1.1"
    assert "APCP_surface" in settings["variables"]["precipitation"]
    write_case(case, tmp_path / "written")
    again = read_case(tmp_path / "written")
    same(case, again)
    same_forcing(case.forcing, again.forcing)


def test_a_download_goes_on_where_it_broke_off(own, server, tmp_path):
    gone = own / "2016.zarr" / "TMP_2maboveground" / "0.14.21"
    content = gone.read_bytes()
    gone.unlink()
    with pytest.raises(DownloadError, match="TMP_2maboveground/0.14.21"):
        weathered(tmp_path, OVER_NEW_YEAR)
    assert len(list((tmp_path / "cache").iterdir())) == 1
    gone.write_bytes(content)
    server.asked = []
    weathered(tmp_path, OVER_NEW_YEAR)
    assert asked(server) == sorted(
        f"/2016.zarr/{name}/0.14.21" for name in SCALE)


def test_a_piece_that_came_wrong_is_asked_for_again(server, tmp_path,
                                                    monkeypatch):
    found, wrong = server.found, []

    def answer(address, headers):
        status, told, content = found(address, headers)
        if "APCP" in address.path and len(wrong) < 1:
            wrong.append(address.path)
            content = content[:-1] + bytes([content[-1] ^ 1])
        return status, told, content
    monkeypatch.setattr(server, "found", answer)
    weathered(tmp_path)
    assert len(wrong) == 1
    assert asked(server).count("/2016.zarr/APCP_surface/0.14.21") == 2


def test_a_piece_that_stays_wrong_is_refused(server, tmp_path, monkeypatch):
    found = server.found

    def answer(address, headers):
        status, told, content = found(address, headers)
        return status, told, content[:-1] + b"!" if content else content
    monkeypatch.setattr(server, "found", answer)
    with pytest.raises(DownloadError, match="is not what the server says"):
        weathered(tmp_path)
    assert not list((tmp_path / "cache").glob("aorc*"))


def test_too_many_cells_stop_before_anything_is_fetched(server, tmp_path):
    """The basin of the small case has nine cells; here they are 3 km wide."""
    wide, dem = small_case(), write_dem(tmp_path / "dem.tif", cells=800)
    wide.grid = replace(wide.grid, dx=3000.0, dy=3000.0)
    weathered(tmp_path, most=9, case=wide, dem=dem)
    server.asked = []
    with pytest.raises(ForcingError) as exc:
        weathered(tmp_path / "other", most=8, case=wide, dem=dem)
    assert "9 cells" in str(exc.value) and "8 is the most" in str(exc.value)
    assert server.asked == []


# ------------------------- the months of PRISM -------------------------
@pytest.fixture
def months(own, tmp_path, monkeypatch):
    """Lets AORC have the rain of these pieces of a year, and PRISM the sum of
    its months, in mm: months({2016: [1, 2]}, {"201601": 50})."""
    folder = tmp_path / "prism"
    with Server(folder) as running:
        monkeypatch.setattr(prism, "ADDRESS", running.address.rstrip("/"))

        def have(pieces, sums):
            for year, numbers in pieces.items():
                for number in numbers:
                    write_piece(own, year, "APCP_surface", number)
            for month, value in sums.items():
                write_map(folder, month, value)
            return running
        yield have


def rain_between(first, last, row, col):
    """What the made-up store has in the hours that end at ``first`` and
    ``last`` and between them, in mm."""
    hours = np.arange(since_1970(first), since_1970(last) + 1)
    return counts("APCP_surface", hours, row, col) * 0.1


def rows_and_cols(forcing):
    """The cells that serve the basin, as AORC counts them."""
    i, j = np.nonzero(forcing.needed)
    return (np.round((forcing.y[i] - 20) * 120).astype(int),
            np.round((forcing.x[j] + 130) * 120).astype(int))


def test_the_rain_of_aorc_is_brought_to_the_whole_month(server, months,
                                                        tmp_path):
    """A case of one day needs the rain of the month around it, also that of
    the last day of the year before, and nothing else of these days."""
    months({2016: range(1, 6)}, {"201601": 50})
    case, said = weathered(tmp_path, monthly_precipitation="prism")
    assert asked(server) == sorted(
        [f"/2016.zarr/{name}/0.14.21" for name in SCALE]
        + [f"/2016.zarr/APCP_surface/{number}.14.21"
           for number in range(1, 6)]
        + ["/2015.zarr/APCP_surface/60.14.21"])
    found = case.forcing.points(case.grid.crs).values["precipitation"]
    month = [datetime(2015, 12, 31, 13, tzinfo=UTC),
             datetime(2016, 1, 31, 12, tzinfo=UTC)]
    for number, (row, col) in enumerate(zip(*rows_and_cols(case.forcing))):
        day = rain_between(DAY.start + HOUR, DAY.end, row, col)
        assert found[:, number] == pytest.approx(
            day * 50 / rain_between(*month, row, col).sum(), rel=1e-6)
    assert found.sum() > 1
    record = case.forcing.record["monthly_precipitation"]
    assert list(record["months"]) == ["2016-01"]
    assert record["months"]["2016-01"]["case_mm"] == pytest.approx(50)
    assert "brought to the monthly sums of PRISM" in said
    assert case.forcing.sources == ("aorc_2015", "aorc_2016", "prism_2016")
    write_case(case, tmp_path / "written")
    same_forcing(case.forcing, read_case(tmp_path / "written").forcing)
    # once all of that is there, no server is needed
    server.asked, server.busy = [], 10**6
    again, _ = weathered(tmp_path, monthly_precipitation="prism")
    assert server.asked == [] and again.sources == case.sources
    same_forcing(case.forcing, again.forcing)


def test_the_other_variables_of_aorc_stay_as_they_are(months, tmp_path):
    months({2016: range(1, 6)}, {"201601": 50})
    with_, _ = weathered(tmp_path, monthly_precipitation="prism")
    without, _ = weathered(tmp_path)
    for name in FORCING_VALUES:
        assert (with_.forcing.values[name].tobytes()
                == without.forcing.values[name].tobytes()) == (
                    name != "precipitation")


def test_a_case_over_two_years_takes_the_months_of_both(server, months,
                                                        tmp_path):
    """December ends at 12 UTC on its last day, in the middle of this case."""
    months({2015: range(55, 60), 2016: range(1, 6)},
           {"201512": 200, "201601": 50})
    case, _ = weathered(tmp_path, OVER_NEW_YEAR, monthly_precipitation="prism")
    found = case.forcing.points(case.grid.crs).values["precipitation"]
    row, col = (v[0] for v in rows_and_cols(case.forcing))
    # the case begins where PRISM's January does
    january = rain_between(OVER_NEW_YEAR.start + HOUR,
                           datetime(2016, 1, 31, 12, tzinfo=UTC), row, col)
    assert found[:, 0] == pytest.approx(january[:24] * 50 / january.sum(),
                                        rel=1e-6)
    early = Period(OVER_NEW_YEAR.start - 6 * HOUR, OVER_NEW_YEAR.end, HOUR)
    case, _ = weathered(tmp_path, early, monthly_precipitation="prism")
    longer = case.forcing.points(case.grid.crs).values["precipitation"]
    assert longer[6:].tobytes() == found.tobytes()
    december = rain_between(datetime(2015, 11, 30, 13, tzinfo=UTC),
                            OVER_NEW_YEAR.start, row, col)
    assert longer[:6, 0] == pytest.approx(
        december[-6:] * 200 / december.sum(), rel=1e-6)


def test_the_first_month_of_aorc_lacks_eleven_hours(own, months, tmp_path):
    """PRISM's February 1979 begins at 12 UTC on January 31, and the first
    hour of AORC is the one that ends at midnight."""
    write_store(own, 1979, [0], old=True)
    months({1979: range(1, 5)}, {"197902": 100})
    start = datetime(1979, 2, 2, tzinfo=UTC)
    case, said = weathered(tmp_path, Period(start, start + 24 * HOUR, HOUR),
                           monthly_precipitation="prism")
    assert "AORC v1.1 lacks up to 11 hours of 1979-02" in said
    row, col = (v[0] for v in rows_and_cols(case.forcing))
    month = rain_between(datetime(1979, 2, 1, tzinfo=UTC),
                         datetime(1979, 2, 28, 12, tzinfo=UTC), row, col)
    found = case.forcing.points(case.grid.crs).values["precipitation"][:, 0]
    assert found == pytest.approx(month[25:49] * 100 / month.sum(), rel=1e-6)


def test_the_last_hours_of_the_last_year_of_aorc(own, months, tmp_path):
    """PRISM's January 2017 begins on December 31, and there is no 2017."""
    for name in SCALE:
        write_piece(own, 2016, name, 60)
    months({2016: range(55, 61)}, {"201612": 90, "201701": 70})
    end = datetime(2016, 12, 31, 23, tzinfo=UTC)
    case, said = weathered(tmp_path, Period(end - 24 * HOUR, end, HOUR),
                           monthly_precipitation="prism")
    assert "11 hours of the period lie in 2017-01" in said
    assert "AORC v1.1 does not have all of that month" in said
    record = case.forcing.record["monthly_precipitation"]
    assert record["left_as_they_are"] == {"2017-01": 11}
    row, col = (v[0] for v in rows_and_cols(case.forcing))
    day = rain_between(end - 23 * HOUR, end, row, col)
    month = rain_between(datetime(2016, 11, 30, 13, tzinfo=UTC),
                         datetime(2016, 12, 31, 12, tzinfo=UTC), row, col)
    found = case.forcing.points(case.grid.crs).values["precipitation"][:, 0]
    assert found[:13] == pytest.approx(day[:13] * 90 / month.sum(), rel=1e-6)
    assert found[13:] == pytest.approx(day[13:], rel=1e-6)


# ----------------------------- what is refused -------------------------
@pytest.mark.parametrize("start, end, said", [
    ("1979-01-31", "1979-02-02", "begins at 1979-02-01 00:00 UTC"),
    ("1960-05-01", "1960-05-02", "begins at 1979-02-01 00:00 UTC"),
    ("2030-05-01", "2030-05-02", "has no year 2030"),
    ("2016-12-31", "2017-01-01", "has no year 2017"),
    ("2016-12-31", "2017-01-01", "can end at 2016-12-31 23:00 UTC")])
def test_a_period_that_aorc_does_not_have(start, end, said, server,
                                          tmp_path):
    when = Period(*(datetime.fromisoformat(v).replace(tzinfo=UTC)
                    for v in (start, end)), HOUR)
    with pytest.raises(DownloadError) as exc:
        weathered(tmp_path, when)
    assert said in str(exc.value)
    assert asked(server) == []


def test_time_steps_and_starts_between_the_hours(server, tmp_path):
    half = timedelta(minutes=30)
    for when, said in (
            (Period(DAY.start, DAY.end, half), "longer than the time step"),
            (Period(DAY.start + half, DAY.end + half, HOUR),
             "no interval of the forcing begins at")):
        with pytest.raises(ForcingError, match=said):
            weathered(tmp_path, when)


@pytest.mark.parametrize("name, key, value", [
    ("TMP_2maboveground/.zarray", "chunks", [24, 128, 256]),
    ("TMP_2maboveground/.zarray", "dtype", "<f4"),
    ("TMP_2maboveground/.zarray", "compressor", {"id": "blosc"}),
    ("TMP_2maboveground/.zarray", "filters", [{"id": "delta"}]),
    ("TMP_2maboveground/.zarray", "order", "F"),
    ("TMP_2maboveground/.zarray", "shape", [8784, 4200, 8401]),
    ("TMP_2maboveground/.zarray", "dimension_separator", "/"),
    ("TMP_2maboveground/.zattrs", "scale_factor", 0.01),
    ("TMP_2maboveground/.zattrs", "add_offset", 273.15),
    ("TMP_2maboveground/.zattrs", "units", "degC"),
    ("TMP_2maboveground/.zattrs", "missing_value", -9999),
    ("TMP_2maboveground/.zattrs", "aorc_version", "v1.2"),
    ("TMP_2maboveground/.zattrs", "_ARRAY_DIMENSIONS",
     ["time", "longitude", "latitude"]),
    ("time/.zattrs", "units", "hours since 1970-01-01"),
    ("time/.zarray", "dtype", "<i8")])
def test_a_store_that_is_laid_out_in_another_way(name, key, value, own,
                                                 server, tmp_path):
    rewritten(own / "2016.zarr" / ".zmetadata",
              lambda said: said["metadata"][name].update({key: value}))
    with pytest.raises(DownloadError) as exc:
        weathered(tmp_path)
    assert "is not laid out as this version of Forktail knows it" in str(
        exc.value)
    assert name.split("/")[0] in str(exc.value)
    assert asked(server) == []


@pytest.mark.parametrize("name, number, shift, said", [
    ("time", 0, 3600.0, "time"), ("latitude", 14, 1 / 120, "latitude"),
    ("longitude", 21, -1 / 120, "longitude")])
def test_axes_that_lie_elsewhere(name, number, shift, said, own, server,
                                 tmp_path):
    path = own / "2016.zarr" / name / str(number)
    values = np.frombuffer(zstandard.ZstdDecompressor().decompress(
        path.read_bytes()), "<f8") + shift
    path.unlink()
    path.write_bytes(packed(values))
    with pytest.raises(DownloadError, match=said):
        weathered(tmp_path)
    assert asked(server) == []


def test_a_metadata_file_that_is_none(own, tmp_path):
    path = own / "2016.zarr" / ".zmetadata"
    path.unlink()
    path.write_text("<html>")
    with pytest.raises(DownloadError, match="cannot be read"):
        weathered(tmp_path)


def test_a_piece_of_another_size(own, tmp_path):
    path = own / "2016.zarr" / "PRES_surface" / "0.14.21"
    path.unlink()
    path.write_bytes(packed(np.zeros(1000, "<i2")))
    with pytest.raises(DownloadError, match="PRES_surface/0.14.21"):
        weathered(tmp_path)


def test_hours_without_a_value(own, tmp_path):
    """The bucket's page says that some hours were masked by mistake. They
    are gaps like those of any other source."""
    def masked(around):
        around[30:32] = NONE
    write_piece(own, 2016, "DLWRF_surface", 0, masked)
    with pytest.raises(ForcingError) as exc:
        weathered(tmp_path)
    # two moments, and the three hours that need one of them
    assert "longwave: 3 records missing" in str(exc.value)
    assert "2016-01-02 05:00 UTC" in str(exc.value)
    case, said = weathered(tmp_path, fill_gaps_up_to=3)
    assert "records filled by a straight line in time: longwave" in said
    assert np.isfinite(case.forcing.points(case.grid.crs).values[
        "longwave"]).all()


def test_a_basin_far_out_at_sea(own, server, tmp_path):
    """The search for the nearest cell with data ends in the pieces next to
    the basin; it does not go on through the whole product."""
    def sea(around):
        around[:] = NONE
    for name in SCALE:
        write_piece(own, 2016, name, 0, sea)
        for block in ("0.14.20", "0.14.22", "0.13.21", "0.15.21"):
            (own / "2016.zarr" / name / block).hardlink_to(
                own / "2016.zarr" / name / "0.14.21")
    with pytest.raises(ForcingError, match="more than 30 cells, about 20 km"):
        weathered(tmp_path, missing_in_basin="nearest")
    assert ({path.rsplit("/")[-1] for path in asked(server)}
            == {"0.13.21", "0.14.21"})


def test_the_sea_has_no_values(own, server, tmp_path):
    """The cell that most of the small basin lies in is empty."""
    def sea(around):
        around[:, 1822 - ROWS[0]] = NONE
    for name in SCALE:
        write_piece(own, 2016, name, 0, sea)
    # the first days are enough to see it; the others are not asked for
    with pytest.raises(ForcingError, match="missing_in_basin"):
        weathered(tmp_path, Period(NEW_YEAR, NEW_YEAR + 60 * 24 * HOUR,
                                   HOUR))
    assert asked(server) == sorted(
        f"/2016.zarr/{name}/0.14.21" for name in SCALE)
    case, said = weathered(tmp_path, missing_in_basin="nearest")
    assert "take the series of the nearest cell that has" in said
    rows = {round((case.forcing.y[i] - 20) * 120)
            for i in np.nonzero(case.forcing.needed)[0]}
    assert 1822 not in rows and rows


# ----------------------------- the configuration -----------------------
def test_the_section_for_aorc(tmp_path):
    options = parse_config(changed("forcing", dict(AORC)), tmp_path).forcing
    assert options.form == "aorc" and options.path is None
    assert (options.stamp, options.utc_offset) == ("end", timedelta(0))
    assert options.wind_height == 10
    assert options.interpolation == "nearest"
    assert (options.missing_in_basin, options.longest_gap,
            options.on_clock_problem) == ("stop", 0, "stop")


@pytest.mark.parametrize("key, value", [
    ("utc_offset_hours", 0), ("stamp", "end"), ("wind_height_m", 10),
    ("path", "met.nc"), ("crs", "EPSG:4326"), ("variables", {}),
    ("elevation", "HGT"), ("stations", []), ("columns", []),
    ("header_lines", 1), ("source", "NOAA")])
def test_what_aorc_says_itself_is_not_asked_of_the_user(key, value,
                                                        tmp_path):
    found = problems(changed("forcing", {**AORC, key: value}), tmp_path)
    assert f"forcing.{key}: is not used with form: aorc" in found


def test_a_period_before_aorc_is_found_early(tmp_path):
    data = changed("forcing", dict(AORC))
    data["period"] = {**data["period"], "start": "1970-10-01",
                      "end": "1971-10-01"}
    assert problems(data, tmp_path) == [
        "period.start: AORC v1.1 begins at 1979-02-01 00:00 UTC, after the "
        "period does, at 1970-10-01 00:00 UTC"]


def with_aorc(tmp_path, **more):
    """The configuration of Camp Branch with the weather of AORC."""
    path = configuration(tmp_path)
    data = yaml.safe_load(path.read_text())
    data["forcing"] = {**AORC, **more}
    data["period"] = {"start": "2016-01-02", "end": "2016-01-03",
                      "timestep_minutes": 60}
    path.write_text(yaml.safe_dump(data))
    return path


def test_build_from_aorc(server, tmp_path, capsys):
    path = with_aorc(tmp_path)
    assert main(["validate", str(path)]) == 0
    assert f"forcing    aorc, kept in {tmp_path / 'cache'}" in (
        capsys.readouterr().out)
    assert server.asked == []
    assert main(["build", str(path)]) == 0
    out = capsys.readouterr().out
    assert "cells of AORC v1.1 serve the basin" in out
    assert "8 files" in out
    # what was said during the download is kept as well
    assert (tmp_path / "out" / "build.txt").read_text() == out
    folder = tmp_path / "out" / "standard_case"
    built = read_case(folder)
    server.asked, server.busy = [], 10**6
    data = yaml.safe_load(path.read_text())
    data["case"]["output_dir"] = str(tmp_path / "again")
    path.write_text(yaml.safe_dump(data))
    assert main(["build", str(path)]) == 0
    assert server.asked == []
    again = tmp_path / "again" / "standard_case"
    for name in ("terrain.nc", "forcing.nc"):
        assert (folder / name).read_bytes() == (again / name).read_bytes()
    same_forcing(built.forcing, read_case(again).forcing)


def test_build_with_the_months_of_prism(server, months, tmp_path, capsys):
    """Only the precipitation of the case is another, and the command says
    beforehand that it will be."""
    asked_of = months({2016: range(1, 6)}, {"201601": 50})
    path = with_aorc(tmp_path)
    data = yaml.safe_load(path.read_text())
    assert main(["build", str(path)]) == 0
    data["forcing"]["monthly_precipitation"] = "prism"
    data["case"]["output_dir"] = str(tmp_path / "by_prism")
    path.write_text(yaml.safe_dump(data))
    capsys.readouterr()
    assert main(["validate", str(path)]) == 0
    cache = tmp_path / "cache"
    assert (f"forcing    aorc, kept in {cache}; the precipitation is brought "
            f"to the months of PRISM, kept in {cache}\n"
            ) in capsys.readouterr().out
    assert asked_of.asked == []
    assert main(["build", str(path)]) == 0
    assert "brought to the monthly sums of PRISM" in capsys.readouterr().out
    assert len(asked_of.asked) == 1
    before, after = (tmp_path / name / "standard_case"
                     for name in ("out", "by_prism"))
    assert (before / "terrain.nc").read_bytes() == (
        after / "terrain.nc").read_bytes()
    before, after = (read_case(folder).forcing for folder in (before, after))
    assert [name for name in FORCING_VALUES if before.values[name].tobytes()
            != after.values[name].tobytes()] == ["precipitation"]


def test_build_from_aorc_and_the_map_of_3dep(server, tmp_path, monkeypatch):
    """The weather needs the elevation of its cells, and the configuration
    names no file that has it."""
    path = with_aorc(tmp_path)
    data = yaml.safe_load(path.read_text())
    built = []
    camp_branch_tile(tmp_path / "usgs")
    with Server(tmp_path / "usgs") as usgs:
        monkeypatch.setattr(threedep, "ADDRESS", usgs.address)
        for dem in (data["dem"], {"map": "3dep"}):
            folder = tmp_path / f"of_{len(built)}"
            data["case"]["output_dir"], data["dem"] = str(folder), dem
            path.write_text(yaml.safe_dump(data))
            assert main(["build", str(path)]) == 0
            built.append(read_case(folder / "standard_case").forcing)
    own, theirs = (forcing.elevation[forcing.needed] for forcing in built)
    assert own.size > 3 and own.std() > 30
    # the tile is made of the DEM of the fixture
    assert theirs == pytest.approx(own, abs=3)


def test_build_without_a_server(server, tmp_path, capsys):
    server.busy = 10**6
    path = with_aorc(tmp_path)
    assert main(["build", str(path)]) == 1
    assert f"{aorc.ADDRESS}/2016.zarr/.zmetadata: 503" in (
        capsys.readouterr().err)
    assert not (tmp_path / "out" / "standard_case").exists()
