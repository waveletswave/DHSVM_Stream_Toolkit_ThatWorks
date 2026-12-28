"""The reference evapotranspiration of a case: what short grass that never
lacks water would give to the air, in every interval of the forcing.

A model that takes the evaporation ready-made needs it, such as EF5; DHSVM
makes its own from the weather and the canopies. It is a part of the standard
case, because it says nothing about a model, and it is made at the places of
the forcing, from their six variables.

The method is the standardized equation for a short crop and hours of the
American Society of Civil Engineers (ASCE-EWRI, 2005, "The ASCE Standardized
Reference Evapotranspiration Equation", ISBN 0-7844-0805-X, Eq. 1): Penman and
Monteith with a grass of 0.12 m and a surface resistance of 50 s/m by day and
200 s/m at night. It is day where the net radiation is above 0.

What is taken from the case, and how:

- The net radiation is 77% of the shortwave, and the longwave of the case less
  what a black surface sends out at the temperature of the air. The report
  estimates the longwave from the temperature, the vapour and the sun, for the
  many stations that do not measure it. The forcing of a case always has it.
- The vapour pressure is the relative humidity times the saturation over water.
- The air pressure is that of the standard atmosphere at the elevation of the
  station or cell (Eq. 34).
- The wind is brought to 2 m above grass (Eq. 67) from the height in
  ``forcing.wind_height_m``. Nothing is assumed where that is missing.

In intervals below 0 the grass takes up dew. They count as 0, as the report
allows for hours (p. 45), and the build says how much that is. An interval may
be as long as MAX_STEP: the equation does not know what a mean over day and
night is. On Camp Branch means over 2 to 6 hours give 1 to 3% less than hours
do in a year, and means over 12 hours 19% less
(docs/audit/ef5_input_set_2026_12_28.md).
"""

from dataclasses import replace
from datetime import timedelta

import numpy as np

from casewright.forcing import ForcingError
from casewright.standard_case import FORCING_FORMS

NAME = "reference_evapotranspiration"
METHOD = ("ASCE-EWRI (2005), standardized reference evapotranspiration for a "
          "short crop, hourly equation; net longwave from the forcing")
MAX_STEP = timedelta(hours=6)
LOWEST_WIND = 0.5           # m; below it the profile of Eq. 67 has no sense
ALBEDO = 0.23               # of the grass
STEFAN_BOLTZMANN = 5.670374419e-8       # W m-2 K-4
MJ_IN_AN_HOUR = 3600 / 1e6              # of 1 W


def wind_at_2_m(wind, height):
    """Wind speed at 2 m above grass from that at ``height`` in m (Eq. 67)."""
    return wind * 4.87 / np.log(67.8 * height - 5.42)


def net_radiation(temperature, shortwave, longwave):
    """What grass keeps of the radiation, in MJ m-2 h-1. The air temperature
    is in degC, the two that come down in W m-2."""
    sent = STEFAN_BOLTZMANN * (np.asarray(temperature) + 273.15) ** 4
    return MJ_IN_AN_HOUR * ((1 - ALBEDO) * shortwave + longwave - sent)


def grass_evapotranspiration(temperature, humidity, radiation, wind,
                             elevation):
    """The reference evapotranspiration in mm h-1 (Eq. 1), below 0 where dew
    forms. The air temperature is in degC, the relative humidity in %, the net
    radiation in MJ m-2 h-1, the wind in m s-1 at 2 m, the elevation in m."""
    day = np.asarray(radiation) > 0
    ground = np.where(day, 0.1, 0.5) * radiation        # Eqs. 65a, 65b
    drag = np.where(day, 0.24, 0.96)                    # Table 1
    growth = np.exp(17.27 * temperature / (temperature + 237.3))
    full = 0.6108 * growth                              # kPa, Eq. 37
    slope = 2503 * growth / (temperature + 237.3) ** 2  # kPa K-1, Eq. 36
    pressure = 101.3 * ((293 - 0.0065 * elevation) / 293) ** 5.26   # Eq. 34
    gamma = 0.000665 * pressure                         # kPa K-1, Eq. 35
    return (0.408 * slope * (radiation - ground)
            + gamma * 37 / (temperature + 273) * wind
            * full * (1 - humidity / 100)) / (
                slope + gamma * (1 + drag * wind))


def add_evapotranspiration(case):
    """Give the forcing of ``case`` its reference evapotranspiration, in mm
    for each interval; return notes for the user."""
    forcing = case.forcing
    if forcing is None:
        raise ForcingError("the case has no forcing to make the reference "
                           "evapotranspiration from")
    height = forcing.settings.get("wind_height_m")
    if height is None:
        raise ForcingError(
            "forcing.wind_height_m is missing: the reference "
            "evapotranspiration takes the wind at 2 m, and nothing says at "
            "which height above the ground that of the forcing blows")
    if height < LOWEST_WIND:
        raise ForcingError(
            f"forcing.wind_height_m is {height:g} m; the wind cannot be "
            f"brought to 2 m from below {LOWEST_WIND:g} m")
    if forcing.step > MAX_STEP:
        raise ForcingError(
            f"the forcing has intervals of {forcing.step}, and the reference "
            "evapotranspiration is made for hours. Up to "
            f"{MAX_STEP // timedelta(hours=1)} hours are taken: a longer "
            "mean mixes day and night")
    used = np.s_[:] if forcing.form == FORCING_FORMS[0] else forcing.needed
    temperature, humidity, wind, shortwave, longwave = (
        forcing.values[name][:, used].astype("float64") for name in (
            "air_temperature", "relative_humidity", "wind_speed",
            "shortwave", "longwave"))
    made = (forcing.step / timedelta(hours=1)) * grass_evapotranspiration(
        temperature, humidity,
        net_radiation(temperature, shortwave, longwave),
        wind_at_2_m(wind, height), forcing.elevation[used])
    dew = _span(-np.minimum(made, 0).sum(axis=0))
    made = np.maximum(made, 0)
    total = _span(made.sum(axis=0))
    values = np.full_like(forcing.values["air_temperature"], np.nan)
    values[:, used] = made
    case.forcing = replace(
        forcing, values={**forcing.values, NAME: values},
        record={**forcing.record, NAME: {
            "method": METHOD, "wind_height_m": height,
            "total_mm": total, "below_0_mm": dew}})
    return [f"reference evapotranspiration: {_said(total)} mm in the period, "
            "for short grass, by the hourly equation of ASCE; intervals "
            f"below 0, dew of {_said(dew)} mm, count as 0"]


def _span(sums):
    """The least and the greatest of the places."""
    return [float(sums.min()), float(sums.max())]


def _said(span):
    """Both ends of a span, or one number where they read the same."""
    low, high = (f"{v:.1f}" for v in span)
    return low if low == high else f"{low} to {high}"
