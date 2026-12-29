"""The melt factor of Snow-17 through the year, as published and in EF5."""

from datetime import date

import pytest

from casewright.ef5.snow import melt_factors

# What a run of EF5 melted a day at a constant temperature, as the share of
# the way from MFMIN to MFMAX (docs/audit/ef5_snow_2026_12_29.md), and what
# the equation of Anderson (2006) gives.
SEASON = [((1, 2), 0.008, 0.013), ((3, 1), 0.029, 0.332),
          ((4, 1), 0.045, 0.594), ((5, 1), 0.063, 0.824),
          ((6, 1), 0.085, 0.972), ((6, 22), 0.102, 1.000),
          ((7, 1), 0.110, 0.992), ((9, 1), 0.168, 0.660),
          ((10, 1), 0.200, 0.406), ((12, 31), 0.308, 0.008)]


@pytest.mark.parametrize("day, ran, published", SEASON)
def test_the_melt_factor_of_a_day(day, ran, published):
    own, anderson = melt_factors(date(2023, *day), 0, 1)
    assert own == pytest.approx(ran, abs=0.001)
    assert anderson == pytest.approx(published, abs=0.001)


def test_the_melt_factors_lie_between_the_two_numbers():
    own, published = melt_factors(date(2023, 6, 21), 0.3, 1.3)
    assert published == pytest.approx(1.3, abs=1e-3)
    assert 0.3 < own < 0.42
    own, published = melt_factors(date(2023, 12, 21), 0.3, 1.3)
    assert published == pytest.approx(0.3, abs=1e-3)
    assert melt_factors(date(2023, 4, 1), 0.7, 0.7) == (0.7, 0.7)
