"""The melt factor of Snow-17, as published and as EF5 has it.

Snow-17 (Anderson, 2006, "Snow Accumulation and Ablation Model - SNOW-17",
NOAA National Weather Service) melts, while it does not rain,

    Mf (Ta - MBASE),   Mf = Sv (MFMAX - MFMIN) + MFMIN   in 6 h

where the season Sv goes from 0 on December 21 to 1 on June 21:

    Sv = 0.5 sin(2 pi N / 366) + 0.5,   N = days since March 21

EF5 has (Snow17Model.cpp:143-144 at ac5b513), with J = days since January 1,

    Sv = 0.5 sin((J - 81 x 2 pi) / 366) + 0.5

where 2 pi stands inside the wrong parenthesis. That goes from 0.01 on January
1 to 0.31 on December 31, in one rise. It is 0.04 on April 1, where the
published one is 0.59, and 0.10 on June 21. Runs with a constant temperature
show the same (docs/audit/ef5_snow_2026_12_29.md).

The build says what this does to the parameters of the user. It does not
change them: no two numbers make the one curve into the other.
"""

import math


def melt_factors(day, least, most):
    """The melt factor on a date, in EF5 and as published, for MFMIN and
    MFMAX."""
    of_year = day.timetuple().tm_yday - 1
    since_march = (day - day.replace(month=3, day=21)).days
    own = math.sin((of_year - 81 * 2 * math.pi) / 366)
    published = math.sin(2 * math.pi * since_march / 366)
    return tuple((0.5 * season + 0.5) * (most - least) + least
                 for season in (own, published))
