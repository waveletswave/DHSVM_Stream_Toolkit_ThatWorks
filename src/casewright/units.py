"""The units that a file of forcing may use, and what their numbers are in
the units of the standard case (standard_case.FORCING_VALUES).

A unit is written as a product of powers, such as `kg m-2 s-1`. Files write
the same unit in other ways, `kg/m2/s`, `kg m**-2 s**-1` or `kg m^-2 s^-1`,
and with names, `mm/hour`; known_unit reads them all. A unit that is not
under UNITS is refused: nothing is guessed from the numbers.
"""

import re

HOUR, DAY = 3600.0, 86400.0

# For each variable: {unit: (factor, offset, power)}. A number of the file is
# number x factor x (length of the interval in s) ^ power + offset in the
# standard case. The power is 1 where the file has a rate and the case an
# amount for the interval, and -1 where it is the other way round.
_RADIATION = {
    "W m-2": (1.0, 0.0, 0),
    "J m-2": (1.0, 0.0, -1),        # of the whole interval
    "kJ m-2": (1e3, 0.0, -1),
    "MJ m-2": (1e6, 0.0, -1),
}
UNITS = {
    "air_temperature": {
        "degC": (1.0, 0.0, 0),
        "K": (1.0, -273.15, 0),
        "degF": (5 / 9, -160 / 9, 0),
    },
    "wind_speed": {
        "m s-1": (1.0, 0.0, 0),
        "km h-1": (1 / 3.6, 0.0, 0),
        "mph": (0.44704, 0.0, 0),
    },
    "relative_humidity": {
        "%": (1.0, 0.0, 0),
        "1": (100.0, 0.0, 0),       # a share
    },
    "shortwave": _RADIATION,
    "longwave": _RADIATION,
    "precipitation": {
        "mm": (1.0, 0.0, 0),
        "cm": (10.0, 0.0, 0),
        "m": (1000.0, 0.0, 0),
        "in": (25.4, 0.0, 0),
        "kg m-2": (1.0, 0.0, 0),    # 1 kg of water on 1 m2 is 1 mm
        "mm h-1": (1 / HOUR, 0.0, 1),
        "mm d-1": (1 / DAY, 0.0, 1),
        "mm s-1": (1.0, 0.0, 1),
        "kg m-2 s-1": (1.0, 0.0, 1),
        "m s-1": (1000.0, 0.0, 1),
    },
    "elevation": {"m": (1.0, 0.0, 0)},
}

_NAMES = {
    "sec": "s", "second": "s", "seconds": "s",
    "hr": "h", "hour": "h", "hours": "h", "day": "d", "days": "d",
    "meter": "m", "meters": "m", "metre": "m", "metres": "m",
    "inch": "in", "inches": "in", "percent": "%",
    "C": "degC", "celsius": "degC", "Celsius": "degC",
    "F": "degF", "fahrenheit": "degF", "Fahrenheit": "degF",
    "kelvin": "K", "Kelvin": "K",
}
_DEGREES = re.compile(r"(?:°|deg|degrees?)[ _]?(c|celsius|f|fahrenheit|k|"
                      r"kelvin)", re.IGNORECASE)
_POWER = re.compile(r"([A-Za-z%]+)([-+]?[0-9]+)?")


def _parts(text):
    """The unit ``text`` as a sorted list of (name, power), or None."""
    text = text.strip()
    found = _DEGREES.fullmatch(text)
    if found:
        letter = found[1][0].upper()
        return [("K" if letter == "K" else f"deg{letter}", 1)]
    if text == "1":
        return []
    powers = {}
    text = text.replace("**", "").replace("^", "")
    for i, part in enumerate(text.split("/")):
        for word in re.split(r"[\s.*()]+", part.strip(" ()")):
            found = _POWER.fullmatch(word)
            if not found:
                return None
            name = _NAMES.get(found[1], found[1])
            power = int(found[2] or 1) * (-1 if i else 1)
            powers[name] = powers.get(name, 0) + power
    return sorted(powers.items())


def known_unit(name, text):
    """The unit of the variable ``name`` that ``text`` is a spelling of, as
    UNITS writes it; None if it is no unit of that variable."""
    parts = _parts(text)
    for unit in UNITS[name]:
        if parts is not None and parts == _parts(unit):
            return unit
    return None


def unit_problem(name, text):
    """Why ``text`` cannot be the unit of the variable ``name``."""
    return (f"{text!r} is no unit of {name}; expected one of "
            + ", ".join(UNITS[name]))


def converted(values, name, unit, seconds):
    """Numbers of the variable ``name`` in ``unit`` as numbers in the unit of
    the standard case, for intervals of ``seconds``."""
    factor, offset, power = UNITS[name][unit]
    factor *= seconds ** power
    return values * factor + offset if (factor, offset) != (1, 0) else values
