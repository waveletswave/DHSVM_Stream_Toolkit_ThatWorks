"""The radiation of the sun at the top of the atmosphere.

It is the most that can reach level ground, and it depends only on the place
and the time. So it tells whether the clock of a series of shortwave is right
(forcing.py), and how the shortwave goes between two moments (aorc.py).

The place of the sun follows the approximate formulas of the U.S. Naval
Observatory, "Computing Approximate Solar Coordinates"
(https://aa.usno.navy.mil/faq/sun_approx), which are good to about 1 arc
minute from 1800 to 2200.
"""

import numpy as np

SOLAR_CONSTANT = 1361.0         # W/m2 at the mean distance of the sun
J2000 = np.datetime64("2000-01-01T12:00:00", "s")
DAY = 86400.0                   # s
TURN = 2 * np.pi
NIGHT = 1e-6                    # W/m2; with less at both ends it is night


def _course(starts, step, lats, lons):
    """The sun over each interval, with the declination, the distance and the
    equation of time of its middle: the hour angle at the start and the width
    of the interval, the two parts of the sine of the height of the sun (the
    first, and the second times the cosine of the hour angle), the hour angle
    at which it sets, and the radiation across its beams."""
    seconds = step.total_seconds()
    starts = np.asarray(starts, "datetime64[s]")
    days = ((starts - J2000) / np.timedelta64(1, "s") + seconds / 2) / DAY
    anomaly = np.radians(357.529 + 0.98560028 * days)
    mean_longitude = np.radians(280.459 + 0.98564736 * days)
    longitude = mean_longitude + np.radians(
        1.915 * np.sin(anomaly) + 0.020 * np.sin(2 * anomaly))
    distance = (1.00014 - 0.01671 * np.cos(anomaly)
                - 0.00014 * np.cos(2 * anomaly))
    tilt = np.radians(23.439 - 0.00000036 * days)
    ascension = np.arctan2(np.cos(tilt) * np.sin(longitude),
                           np.cos(longitude))
    declination = np.arcsin(np.sin(tilt) * np.sin(longitude))[:, None]

    # hour angles of the two ends, 0 when the sun is highest; the first from
    # minus pi to pi. J2000 is a noon, so the days since then give the time
    width = TURN * seconds / DAY
    first = (TURN * (days % 1)[:, None] - width / 2
             + (mean_longitude - ascension)[:, None]
             + np.radians(np.asarray(lons, "float64")))
    first = (first + np.pi) % TURN - np.pi

    lats = np.radians(np.asarray(lats, "float64"))
    constant = np.sin(lats) * np.sin(declination)
    swing = np.cos(lats) * np.cos(declination)
    # the hour angle at which the sun sets: 0 where it does not rise and pi
    # where it does not set
    sets = np.arccos(np.clip(-np.tan(lats) * np.tan(declination), -1, 1))
    return (first, width, constant, swing, sets,
            SOLAR_CONSTANT / distance[:, None] ** 2)


def _mean(first, width, constant, swing, sets, beam):
    total = 0.0
    for noon in (0.0, TURN):    # an interval may reach into the next day
        low = np.maximum(first, noon - sets)
        high = np.maximum(np.minimum(first + width, noon + sets), low)
        total = total + (constant * (high - low)
                         + swing * (np.sin(high) - np.sin(low)))
    return beam * np.maximum(total, 0) / width


def sky_radiation(starts, step, lats, lons):
    """The mean radiation on level ground at the top of the atmosphere over
    each interval, W/m2, as (interval, place).

    ``starts`` are the starts of the intervals in UTC (datetime64) and
    ``step`` is their length, a timedelta of at most a day. ``lats`` and
    ``lons`` are in degrees, north and east.

    The declination and the distance of the sun and the equation of time are
    those of the middle of the interval. The sun then moves with its hour
    angle, and its height is integrated over the part of the interval in
    which it is above the horizon. The value at the middle would be 0 for an
    hour in which the sun rises at half past.
    """
    return _mean(*_course(starts, step, lats, lons))


def curve_of_the_sun(starts, step, lats, lons):
    """What the mean of the shortwave at the two ends of an interval is
    multiplied by to get the mean over the interval, as (interval, place):
    the ratio of the two at the top of the atmosphere. It is 0 where the sun
    is up at neither end: an interval is shorter than a day with its light.

    One place of the sun, that of the middle, serves the interval and both of
    its ends. With another one for an end, an hour that ends within seconds
    of sunrise would divide a little light by next to none.
    """
    course = _course(starts, step, lats, lons)
    first, width, constant, swing, _, beam = course
    ends = beam / 2 * sum(np.maximum(constant + swing * np.cos(angle), 0)
                          for angle in (first, first + width))
    whole = _mean(*course)
    return np.divide(whole, ends, out=np.zeros_like(whole),
                     where=ends > NIGHT)
