"""The evapotranspiration of short grass, for models that take it
ready-made."""

import json
from dataclasses import replace
from datetime import timedelta

import netCDF4
import numpy as np
import pytest
from test_forcing import forced, gridded, period, same_forcing, weather
from test_standard_case import case as small_case

from casewright.evapotranspiration import (NAME, add_evapotranspiration,
                                           grass_evapotranspiration,
                                           net_radiation, wind_at_2_m)
from casewright.forcing import ForcingError
from casewright.standard_case import CaseError, read_case, write_case

# ASCE-EWRI (2005), appendix C: Greeley, Colorado, 1462.4 m, from July 1,
# 2000, 16:00 UTC on, as the documentation of shyft gives it
# (docs/audit/ef5_input_set_2026_12_28.md). Air temperature in degC, vapour
# pressure in kPa, wind at 3 m in m/s, net radiation in MJ m-2 h-1 and the
# reference evapotranspiration of short grass in mm.
GREELEY = np.array([
    (30.9, 1.09, 4.07, 1.441, 0.61), (31.2, 1.15, 3.58, 1.009, 0.48),
    (29.1, 1.21, 1.15, 0.244, 0.14), (28.3, 1.21, 3.04, 0.229, 0.22),
    (26.0, 1.13, 2.21, 0.044, 0.12), (22.9, 1.20, 1.04, -0.016, 0.04),
    (20.1, 1.35, 0.58, -0.015, 0.01), (19.9, 1.35, 0.95, -0.015, 0.02),
    (18.4, 1.32, 0.30, -0.015, 0.01), (16.5, 1.26, 0.50, -0.014, 0.01),
    (15.4, 1.34, 1.00, -0.014, 0.01), (15.5, 1.31, 0.68, -0.014, 0.01),
    (13.5, 1.26, 0.69, -0.014, 0.01), (13.2, 1.24, 0.29, 0.009, 0.01),
    (16.2, 1.31, 1.24, 0.340, 0.10), (20.0, 1.36, 1.28, 0.616, 0.19),
    (22.9, 1.39, 0.88, 1.096, 0.32), (26.4, 1.25, 0.72, 1.524, 0.46),
    (28.2, 1.17, 1.52, 1.888, 0.60), (29.8, 1.03, 1.97, 2.171, 0.72),
    (30.9, 1.02, 2.07, 2.164, 0.73), (31.8, 0.98, 2.76, 2.239, 0.79),
    (32.5, 0.87, 2.90, 1.964, 0.74), (32.9, 0.86, 3.10, 1.485, 0.62),
    (32.4, 0.93, 2.77, 0.905, 0.44), (30.2, 1.14, 3.41, 0.593, 0.35),
    (30.6, 1.27, 2.78, 0.461, 0.29), (28.3, 1.27, 2.95, 0.065, 0.17),
    (25.9, 1.17, 3.27, -0.120, 0.10)])
WIND = {"wind_height_m": 10}


def at_a_station(tmp_path, values=None, **more):
    """The case of test_forcing.py with one station and the
    evapotranspiration, and what is said about it."""
    case, _ = forced(tmp_path, values, **{**WIND, **more})
    return case, "\n".join(add_evapotranspiration(case))


def on_a_grid(tmp_path, **more):
    """The case where the basin lies on four cells, the one in the north-east
    without data."""
    grid = small_case().grid
    case, _ = gridded(
        tmp_path, west=grid.west + 1.4 * grid.dx - 2500,
        north=grid.north - 1.6 * grid.dy + 2500, no_data=[(0, 1)],
        more={**WIND, "missing_in_basin": "nearest"}, **more)
    return case, "\n".join(add_evapotranspiration(case))


def steady(count, light=200.0):
    """Weather that does not change."""
    return dict(air_temperature=np.full(count, 20.0),
                wind_speed=np.full(count, 3.0),
                relative_humidity=np.full(count, 50.0),
                shortwave=np.full(count, light),
                longwave=np.full(count, 330.0),
                precipitation=np.zeros(count))


# ----------------------------- the equation ----------------------------
def test_the_hours_of_the_report():
    temperature, vapour, wind, radiation, expected = GREELEY.T
    full = 0.6108 * np.exp(17.27 * temperature / (temperature + 237.3))
    found = grass_evapotranspiration(
        temperature, 100 * vapour / full, radiation, wind_at_2_m(wind, 3.0),
        1462.4)
    assert abs(found - expected).max() < 0.0055     # it has two decimals
    assert (radiation < 0).sum() == 9               # and nights are in it


def test_dew_is_below_zero():
    assert grass_evapotranspiration(5.0, 100.0, -0.2, 1.0, 500.0) < 0


def test_the_wind_is_brought_to_2_m():
    """FAO-56, table in annex 2: 0.748 from 10 m."""
    assert wind_at_2_m(1.0, 2.0) == pytest.approx(1.0, abs=5e-4)
    assert wind_at_2_m(1.0, 10.0) == pytest.approx(0.748, abs=5e-4)
    assert wind_at_2_m(4.0, 3.0) == pytest.approx(3.68, abs=5e-3)


def test_net_radiation():
    """77% of the shortwave, and the longwave less what a surface at air
    temperature sends out: 418.77 W/m2 at 20 degC."""
    watts = 0.77 * 500 + 300 - 418.77
    assert net_radiation(20.0, 500.0, 300.0) == pytest.approx(
        watts * 3600 / 1e6, abs=1e-4)


# ----------------------------- in a case -------------------------------
def test_a_station_gets_it(tmp_path):
    values = weather(24, wind_speed=np.linspace(0.5, 5, 24))
    case, said = at_a_station(tmp_path, values)
    found = case.forcing.values[NAME]
    assert found.shape == (24, 1) and found.dtype == "float32"
    expected = grass_evapotranspiration(
        values["air_temperature"], values["relative_humidity"],
        net_radiation(values["air_temperature"], values["shortwave"],
                      values["longwave"]),
        wind_at_2_m(values["wind_speed"], 10), 731.5)
    assert (expected < 0).any() and (expected > 0.2).any()
    assert found[:, 0] == pytest.approx(np.maximum(expected, 0), abs=1e-5)
    assert case.problems() == []
    # what it is made by and what was cut off is said and kept
    lost = -expected[expected < 0].sum()
    assert f"{expected[expected > 0].sum():.1f} mm" in said
    assert "ASCE" in said and "short grass" in said
    kept = case.forcing.record[NAME]
    assert kept["below_0_mm"] == [pytest.approx(lost, abs=0.01)] * 2
    assert "ASCE-EWRI (2005)" in kept["method"]
    assert kept["wind_height_m"] == 10


def test_a_grid_gets_it_where_it_serves_the_basin(tmp_path):
    case, _ = on_a_grid(tmp_path)
    found, needed = case.forcing.values[NAME], case.forcing.needed
    assert needed.tolist() == [[True, False], [True, True]]
    assert found.shape == (24, 2, 2) and found.dtype == "float32"
    assert np.isfinite(found[:, needed]).all() and found[:, 0, 0].sum() > 1
    assert np.isnan(found[:, ~needed]).all()
    # it is a series of the places of the basin like the others
    points = case.forcing.points(case.grid.crs)
    assert points.values[NAME].shape == (24, 3)
    assert case.problems() == []


def test_the_air_is_thinner_in_the_mountains(tmp_path):
    """The psychrometer constant follows the elevation of the place."""
    found = {}
    for height in (0.0, 3000.0):
        folder = tmp_path / f"{height:g}"
        folder.mkdir()
        case, _ = on_a_grid(folder, height=height)
        found[height] = case.forcing.values[NAME][:, 0, 0].sum()
    assert found[3000] != pytest.approx(found[0], rel=0.01)


@pytest.mark.parametrize("minutes", [15, 30, 60, 180, 360])
def test_the_sum_does_not_depend_on_the_step(minutes, tmp_path):
    """Weather that does not change gives a day the same in every step."""
    step = timedelta(minutes=minutes)
    count = timedelta(days=1) // step
    case, _ = at_a_station(
        tmp_path, steady(count), table_=dict(step=step),
        when=period(count, step=step), on_clock_problem="report")
    hourly = grass_evapotranspiration(
        20.0, 50.0, net_radiation(20.0, 200.0, 330.0), wind_at_2_m(3.0, 10),
        731.5)
    assert case.forcing.values[NAME].sum() == pytest.approx(24 * hourly,
                                                            rel=1e-5)


def test_what_cannot_be_made(tmp_path):
    with pytest.raises(ForcingError, match="no forcing"):
        add_evapotranspiration(small_case())
    # without the height of the wind
    case, _ = forced(tmp_path)
    before = case.forcing
    with pytest.raises(ForcingError, match="forcing.wind_height_m"):
        add_evapotranspiration(case)
    assert case.forcing is before
    # so near to the ground that the wind profile says nothing
    case, _ = forced(tmp_path, wind_height_m=0.2)
    with pytest.raises(ForcingError, match="0.2 m"):
        add_evapotranspiration(case)
    # half a day is neither day nor night
    step = timedelta(hours=12)
    case, _ = forced(tmp_path, steady(4), period(4, step=step),
                     table_=dict(step=step), on_clock_problem="report",
                     **WIND)
    with pytest.raises(ForcingError, match="12:00:00.*6 hours"):
        add_evapotranspiration(case)


# ----------------------------- the standard case -----------------------
@pytest.mark.parametrize("make", [at_a_station, on_a_grid])
def test_a_case_keeps_it(make, tmp_path):
    first, _ = make(tmp_path)
    write_case(first, tmp_path / "a")
    second = read_case(tmp_path / "a")
    same_forcing(first.forcing, second.forcing)
    manifest = json.loads((tmp_path / "a" / "manifest.json").read_text())
    assert manifest["forcing"]["units"][NAME] == "mm"
    assert "ASCE" in manifest["forcing"]["record"][NAME]["method"]
    with netCDF4.Dataset(tmp_path / "a" / "forcing.nc") as nc:
        assert nc[NAME].units == "mm"
        assert nc[NAME].cell_methods == "time: sum"
        assert "short grass" in nc[NAME].long_name
        # the table of standard names has none for it
        assert "standard_name" not in nc[NAME].ncattrs()


def test_a_case_without_it_has_no_trace_of_it(tmp_path):
    case, _ = forced(tmp_path)
    write_case(case, tmp_path / "a")
    assert NAME not in read_case(tmp_path / "a").forcing.values
    manifest = (tmp_path / "a" / "manifest.json").read_text()
    assert NAME not in manifest
    with netCDF4.Dataset(tmp_path / "a" / "forcing.nc") as nc:
        assert NAME not in nc.variables


@pytest.mark.parametrize("change", [
    lambda v: v - 1, lambda v: v + 10, lambda v: v * np.nan,
    lambda v: v[:-1], lambda v: v.astype("float64")])
def test_a_case_refuses_a_wrong_one(change, tmp_path):
    case, _ = at_a_station(tmp_path)
    values = dict(case.forcing.values)
    values[NAME] = change(values[NAME])
    case.forcing = replace(case.forcing, values=values)
    with pytest.raises(CaseError, match=NAME):
        write_case(case, tmp_path / "a")
