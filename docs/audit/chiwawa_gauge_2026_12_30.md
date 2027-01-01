# Chiwawa against a gauge (T23), 2026-12-30

DHSVM-PNNL `e6f333d`, wader `94c5b3c` (for the page of the report `ca3fdf2`),
pyflwdir 0.6.0, GRASS 8.3.2. Scripts: `scripts/acceptance/t23_runs.py`,
`t23_gauge.py`, `t23_again.py`, `t23_prism.py`, `t23_figures.py` and
`t23_report.py`; tables and figures in `chiwawa_gauge_2026_12_30/`. Issue #83.
The maintainer confirmed it before the runs, with the six runs, the years and
every measure below.

`casewright` is the name that Forktail had until January 1, 2027.

So far every flow in this repository was compared with that of another run.
Here the flow that DHSVM gives for Chiwawa is compared with a measured one,
that of USGS 12456500, Chiwawa River near Plain, Washington, in the 22 water
years 1992 to 2013. Nothing is calibrated, and no number of the flow is a
condition. No year, no run and no measure was changed after the flow had been
compared. Eleven runs were added then, to find the reason of what had come
out. Two flows were known before, from trials, and stand in the issue: in the
water year 1992 531 mm with PNNL's weather and the defaults, and 894 mm with
PNNL's values. The gauge has 855 mm. No setting was chosen by them.

## In short

- **From a boundary and a DEM alone the flow is a third too low here.** With
  AORC and every default of this package (run A) 719 mm flow off in a year, in
  the mean of the 22 years. The gauge has 1,076 mm. Each year is too low, by 16
  to 48%. The single days have an NSE of 0.55 and a KGE of 0.40. The mean of
  the other years on the same day of the calendar has 0.63 and 0.72, so this
  run says less about a day than the calendar does.
- **AORC has too little precipitation behind the crest of the Cascades.** It
  has 110 mm a year less than the newest of PRISM's three mean maps and 315 mm
  less than the oldest. The gauge, these two maps and the one snow station in
  the basin say so without a model. It is likely to be the larger part of what
  is missing.
- **The default trees probably use too much water.** A evaporates 559 mm a
  year, and C, the same values with PNNL's weather, 683 mm. The precipitation
  of PRISM, by its newest and its oldest mean, less the measured flow leaves
  322 and 526 mm. The models of the USGS for two basins nearby have 424 and
  485 mm (*reported*).
- **PNNL's example fits much better, and for reasons that are wrong.** It has
  1% too much flow, an NSE of 0.77 and a KGE of 0.86. For the year two mistakes
  cancel: its precipitation is too low, and it evaporates 219 mm, where these
  two basins have 424 and 485 (*reported*). For the days two others hold its
  snow back: it reads its weather three hours late, and its maps of the terrain
  shading (slope, aspect and shadows) lose a tenth of the sunlight. With these
  put right the NSE is 0.50, and the calendar has 0.63.
- **Terrain shading is not what is missing most.** This package leaves it out.
  In PNNL's example with its mistakes put right the days have an NSE of 0.50
  with it and 0.48 without it. Either way the snow melts too fast: May has 45%
  too much water, and the highest 1% of the days 47 and 51%. With the default
  values it is worth little as well. Against maps made from the DEM a year
  without it has 0.8% less flow in C and 0.1% less in A, and May 6.8 and 4.2%
  less.
- The other routing engine changes the flow of a year by 1.2% and its NSE by
  0.006.
- Two of the nine criteria are not met, each by a little and for a reason that
  is known. No default is changed because of this comparison.

## What is compared

**The gauge.** The daily mean flow from `api.waterdata.usgs.gov` (parameter
00060, statistic 00003), as it was sent on 2026-12-30: 8,036 days, each once,
all of them approved (`gauge_days.csv`; address and checksum in
`sources.csv`). The USGS estimated 1,342 of them, 1,303 from November to
March. That is 39% of the days of these months and 28% of their water, so the
flow of the winter is the least certain. Nothing regulates or diverts the
river above the gauge (*reported*, USGS 2001). The gauge has 170 square miles,
440.3 km2. The basin of the case has 445.95 km2, 1.3% more. Each flow is given
in mm over its own area.

**The runs.**

| | weather | soil, vegetation, soil depth, constants | network | water years |
|---|---|---|---|---|
| A | AORC | the defaults of this package | pyflwdir | 1992-2013 |
| B | AORC | those of PNNL's example | pyflwdir | 1998-2003 |
| C | PNNL's 13 tables | the defaults of this package | pyflwdir | 1992-2013 |
| D | PNNL's | those of PNNL's example | pyflwdir | 1992-2013 |
| E | PNNL's | PNNL's example as it is, with terrain shading | PNNL's | 1992-2013 |
| F | AORC | the defaults of this package | GRASS | 1998-2003 |

A is what a user gets: the configuration of `casewright init` with the
boundary and the DEM of Chiwawa. A to D say how much comes from the weather
and how much from the values. E is the example that everybody can run. F is A
with the other routing engine. B and F have six years, those for which Sun et
al. (2018) calibrated DHSVM at this gauge, because a year with AORC takes half
an hour.

Eleven runs were added after the comparison, and are in no table of A to F. *A
that goes on* (`A_goes_on`) is A in the years 2004 and 2009, with which two of
its rows begin, from the state at the end of the row before. *E without terrain
shading* (`E_no_shading`) is E with `Shading = FALSE`, all 22 years. The other
nine came on 2026-12-31, after two reviews of this record. In four of them
three things that are wrong in PNNL's example are put right one after the
other, again in all years: its weather no longer comes three hours late
(`E_clock`), no old snow lies in the basin at the start either (`E_mended`),
and its maps of the terrain shading keep the sunlight, too (`E_right_maps`).
`E_mended_no_shading` is `E_mended` without terrain shading. The last five have
terrain shading with the default values. `C_right_maps` is C with the maps that
keep the light, `C_pnnl_maps` C with those of PNNL's example, and `C_own_maps`
C with maps that owe nothing to PNNL's programs, all three in all years.
`A_right_maps` and `A_own_maps` are A with the first and the last of these
maps, in the six years of B and F.

**What A sets that the example of `casewright init` does not:** the files and
the grid of the basin; the hydraulic geometry `pacific_mountain_system`;
`max_stranded_share: 0.02`, for the 0.43% of the basin whose water reaches no
channel; `soil.missing_in_basin: nearest`, since SOLUS100 has no soil on rock
and under water; the land cover of 2002 in all years, so that no change of the
flow comes from a change of the map; steps of 3 h; and `fill_gaps_up_to: 97`,
for the holes below. Everything else is a default.

**The two sets of values.** In the mean of the basin (`values.csv`):

| | defaults | PNNL's example |
|---|---|---|
| kinds of vegetation and of soil | 12 and 2 | 1 and 1 |
| covered by trees | 73% | 15% |
| leaf area of the trees, January and July | 3.9 and 4.0 | 5.0 |
| least resistance of their stomata, s/m | 139 | 666 |
| leaf area of the low plants, January and July | 2.4 and 2.7 | 3.0 |
| depth of the soil, and of the roots in it, m | 2.48, 1.00 | 1.31, 0.40 |
| water between field capacity and wilting point in reach of the roots, mm | 123 | 40 |

PNNL's example has the same low trees in every cell, on rock as well as in the
forest. It is an example, and not a description of the basin that somebody
checked.

**The weather.** AORC has 865 cells for the basin, PNNL's example 13 tables,
from the grid of Livneh et al. In the mean of the 22 years AORC has 1,288 mm
of precipitation and PNNL's weather 1,325. AORC is the warmer of the two, with
4.1 against 2.9 degC. PRISM has 4.3 degC for 1971 to 2000 and 4.7 for 1991 to
2020 (`prism_places.csv`).

E takes the stamps of PNNL's tables as the start of the three hours, as the
example does, and so reads its weather three hours late
(`forcing_2026_12_27.md`). C and D take them as the end, which is right. What
that does to E is told below ("Why PNNL's example fits the days so well").

**Holes of AORC.** NOAA's store is made of pieces of 128 by 256 cells. The one
of Chiwawa has no value for some whole days of UTC, each time in one variable
(`holes.csv`):

| | hours | variable |
|---|---|---|
| July 25 to 28, 1996 | 96 | longwave radiation |
| February 12, 1998 | 24 | longwave radiation |
| December 9 to 12, 1998 | 96 | northward wind |
| September 13 to 15, 2006 | 72 | longwave radiation |

The eight pieces around it have all of these hours. NOAA announced in April
2026 that values had been masked by mistake and that the stores are written
again ([registry](https://registry.opendata.aws/noaa-nws-aorc), *reported*);
these files are those of December 2023. No precipitation is missing. The
builds stopped at one of these holes when the runs had begun. Since then
`fill_gaps_up_to: 97` fills them with a straight line, which was decided and
written into the issue before any flow was compared. A straight line between
two afternoons gives the nights in between the longwave radiation of the
afternoon: 18 to 62 W/m2 more than the four days before and after have. In the
days of the longest hole, at the end of July 1996, A evaporates 16 mm. It is
11 to 12 mm in as many days before and after, and 16 mm in C, whose weather has
no hole (by hand). So this hole is worth about 5 mm at most, and the others
less.

**A day** of the runs is one of Pacific Standard Time. A day of the gauge
follows summer time, so for a part of the year the two are an hour apart. The
steps of 3 h cannot follow that.

**The rows.** With AORC each water year is a run of its own. It begins with
the state that the year before left on October 1. A goes in four rows of years
side by side, and each row begins cold one year before the first that counts.
C, D and E run from October 1990 to September 2013 without a stop, and their
first year does not count.

**The programs.** The inputs of A to F were built by the package at `4055ec8`
and `a4881d4`, which differ in a comment only. This branch has taken in what
came to `main` after that. The merged code, `db09f29`, writes the same input
for A and C in 2013, but for the words of two comments in DHSVM's `INPUT`. From
a new clone of this branch, with the soil and the land cover downloaded again,
one of the short runs, `C_cover`, gave its output and its last state once more,
each file byte for byte. `C_own_maps` and `A_own_maps` ran before
`t23_runs.py` had these names: another script gave it these maps in the place
of the mended ones. As it is now it builds the same input for both, file for
file, but for the name of a folder in two of them and a map of the sky that is
not read (by hand). All 97 pieces of the runs took 43 hours of one core.

## Whether the comparison is right

| criterion of the issue | found | by |
|---|---|---|
| 1. every day of the gauge once | 8,036 of 8,036 | `t23_runs.py days` |
| 2. a second build writes the same files | 2,668 files of A, B, F and C in rows for 1998, each with the same content (`second_build.csv`) | `t23_runs.py again` |
| 3. the precipitation of a year of A, B and F is that of AORC by GDAL within 0.1% | 33 of 34 years; **not met** by F in 1998, with 0.112% | `t23_gauge.py`, `rain_check.csv` |
| 4. wader finds only what is expected | nothing else in 97 inputs, with 40 rules at `94c5b3c` | `t23_runs.py run`, `wader.csv` |
| 5. every run ends well, mass error within 0.1% or 0.5 mm | 97 of 97; the largest mass error is 0.04% of the precipitation | `t23_runs.py run`, `runs.csv` |
| 6. the rows change no year of C by more than 0.1% | 20 of 22 years; **not met** in 2004, with 0.22%, and in 2009, with 0.95% | `t23_gauge.py`, `rows_check.csv` |
| 7. a second program finds every number again | all 12,953 | `t23_again.py` |
| 8. tests find mistakes made on purpose | 90 tests | `pytest tests/test_t23_gauge.py` |
| 9. nothing changed after the comparison | no run, no year and no measure; eleven runs were added (above) | the history of issue #83 and of this branch |

Two of them are not met.

**3, the precipitation of F in 1998.** In every year the runs with AORC have
0.04 to 0.11% less precipitation than AORC has over the basin. That is how
DHSVM finds the station of a cell. It moves each station to the centre of one
of its own cells of 90 m, and where two stations are then equally near, it
takes the first one in the list (`InitMetSources.c`, `CalcWeights.c`,
*source*). The list begins in the south, where it is drier. Done in this way,
the water year 2013 has 1,250.10 mm on the basin of A, as the run has
(1,250.1). By the true distance it has 1,251.34, and AORC 1,251.2 (by hand). In
F another 0.02% are missing, because the basin that GRASS finds has another
edge: 165 cells of A are not in it, and 142 others are. So the limit was too
narrow by a hair, and no precipitation is lost.

**6, the rows.** In two of the 22 years, 2004 and 2009, C has less flow in the
rows than without a stop, by 0.22 and by 0.95%. Both begin a row, so they come
one year after a cold start. For 1992 one such year was enough: two trials that
began cold in October 1987 and in October 1990 differ in it by 0.013%, and in a
month by 0.2% at most (issue #83, repeated in a review). The issue took that
for the rule. It is none. For A the same was asked with a run that was added
after the comparison (`A_goes_on`): 2004 and 2009 from the state in which the
row before them ended (`rows_of_a.csv`).

| A, mm | in the rows | from the state of the row before | the rows change it by |
|---|---|---|---|
| 2004 | 617.7 | 619.8 | -0.34% |
| 2009 | 676.3 | 678.2 | -0.28% |

Beside what A lacks in these years, 38 and 24%, that is little. The numbers of
A in this record are those of the rows, as they were planned.

## The flow

![Daily flow](chiwawa_gauge_2026_12_30/daily_flow.png)

*The flow of each day of the water years 1992 to 2013, on a logarithmic axis,
with the precipitation of A above it. At the bottom: how much more or less
than the gauge a run has had since October 1991. C is drawn there only, so that
the days of the others can be told apart. Its days are in the next figure.*

![Daily flow of C](chiwawa_gauge_2026_12_30/daily_flow_c.png)

*The same for C alone, on the same axes, with the precipitation of PNNL's
weather above it.*

The tables are `volume.csv`, `fit.csv`, `years.csv`, `low_high.csv` and
`time.csv` (*run*). NSE is the efficiency of Nash and Sutcliffe, KGE that of
Gupta et al. (2009), whose three parts `fit.csv` and `years.csv` have too. Both
are 1 for a perfect run. The calendar is the yardstick: for each day the mean
of the other 21 years on that day, from the gauge itself.

| 1992 to 2013, mm a year | gauge | A | C | D | E |
|---|---|---|---|---|---|
| year | 1,076 | 719 (-33%) | 636 (-41%) | 1,060 (-2%) | 1,085 (+1%) |
| November to March | 183 | 201 (+10%) | 93 (-49%) | 95 (-48%) | 97 (-47%) |
| April | 106 | 67 (-36%) | 32 (-70%) | 71 (-34%) | 57 (-47%) |
| May | 268 | 137 (-49%) | 106 (-60%) | 389 (+45%) | 300 (+12%) |
| June | 270 | 154 (-43%) | 206 (-24%) | 317 (+18%) | 295 (+10%) |
| July | 147 | 80 (-45%) | 110 (-25%) | 100 (-32%) | 180 (+23%) |
| August | 50 | 31 (-38%) | 38 (-24%) | 36 (-28%) | 80 (+60%) |
| the highest 1% of the days, mm in all | 1,586 | 883 (-44%) | 1,136 (-28%) | 2,396 (+51%) | 1,613 (+2%) |
| a low day (5th percentile), mm | 0.46 | 0.50 (+9%) | 0.33 (-28%) | 0.28 (-39%) | 0.30 (-35%) |

| the single days, 1992 to 2013 | calendar | A | C | D | E |
|---|---|---|---|---|---|
| NSE | 0.63 | 0.55 | 0.51 | 0.48 | 0.77 |
| NSE without the estimated days | 0.61 | 0.52 | 0.47 | 0.45 | 0.75 |
| KGE | 0.72 | 0.40 | 0.43 | 0.59 | 0.86 |
| its correlation | 0.80 | 0.85 | 0.80 | 0.87 | 0.90 |
| its spread | 0.82 | 0.52 | 0.66 | 1.39 | 1.09 |

| 1998 to 2003 | gauge | calendar | A | F | B | C | D | E |
|---|---|---|---|---|---|---|---|---|
| year, mm | 1,090 | | 723 | 714 | 1,041 | 651 | 1,069 | 1,098 |
| against the gauge | | | -34% | -35% | -5% | -40% | -2% | +1% |
| NSE | | 0.62 | 0.48 | 0.48 | 0.67 | 0.60 | 0.52 | 0.81 |
| KGE | | 0.69 | 0.37 | 0.36 | 0.74 | 0.45 | 0.62 | 0.89 |

- *The year.* With the defaults it is too low in every one of the 22 years: by
  16 to 48% with AORC, by 20 to 56% with PNNL's weather. With PNNL's values
  the mean is within 5% of the gauge, and the single years lie between -25%
  and +28%.
- *The days.* Of the runs over all years only E does better than the calendar,
  and for reasons that are wrong (below). In the six years B does so too.
- *The season.* From April to July A lacks 351 mm, nearly all of what it lacks
  in a year. In the winter it has a little too much. With PNNL's weather only
  half of the winter's flow is there, whatever the values are. AORC is 1.2 degC
  warmer, so more of the winter runs off at once. Half of the water of a year
  has passed 10 days too early in A, 15 days too late in C, 3 in D and 11 in E.
- *The dates.* The shift by whole days that fits best is none for A, D and E. C
  is a day late, but moving it changes its correlation from 0.798 to 0.805 only
  (`time.csv`). So the days of the runs and of the gauge lie side by side.
- *The largest day* of a year is 45% lower than that of the gauge in A, 47%
  higher in D and 3% higher in E, each the median of the 22 years (by hand,
  from `years.csv`).
- *The floods of autumn and winter are in no run.* In five years the largest
  day of the gauge is not in spring: November 30, 1995, November 13, 1999,
  October 21, 2003, January 19, 2005 and November 7, 2006, with 9 to 34 mm.
  None of A, C, D and E reaches half of that on the day or on the days beside
  it. The rain is there: 77 to 180 mm in the three days up to it in AORC, 85 to
  258 mm in PNNL's weather (by hand, from the files of the days). But in these
  days and the one after them the soil of A takes in 74 to 92% of it in the
  four floods of autumn, and 14 to 37 mm reach the channels, where the gauge
  has 31 to 85 mm. PNNL's weather is colder, and but for October 2003 the snow
  keeps a part of it too. In January 2005 the snow keeps most of it in every
  run (by hand, from DHSVM's `Mass.Balance`). The soil of PNNL's example is
  about half as deep and does the same, so this is not a matter of the defaults
  alone.
- *The other engine.* F has 1.2% less flow than A, and its days have an NSE of
  0.9995 against those of A (by hand). What separates the runs from the gauge
  is not the routing.

**Why PNNL's example fits the days so well.** D has the values of E, nearly its
precipitation and nearly its flow of the year, and yet its days fit far worse.
PNNL's example has terrain shading (slope, aspect and shadows), and this
package leaves it out (PLAN.md, section 7). DHSVM reads for each month and each
step of the day a map of how much of the direct sunlight a cell gets, with all
three in one number (`MakeLocalMetData.c:174-208`, *source*). Without the maps
(`Shading = FALSE`) every cell gets the sunlight of flat, open ground, a north
slope as much as a south slope. So E was run once more with nothing changed but
that (`E_no_shading`). It is then nearly where D is.

That is not what terrain shading is worth here. Three things are wrong in the
example, and two of them act through these maps. They were put right one after
the other, each time for all years:

| 1992 to 2013, mm a year | gauge | E, as it is | E without its maps | E, its clock right | and no old snow | and maps that keep the light | the same without maps |
|---|---|---|---|---|---|---|---|
| run |  | `E` | `E_no_shading` | `E_clock` | `E_mended` | `E_right_maps` | `E_mended_no_shading` |
| year | 1,076 | 1,085 (+1%) | 1,070 (-1%) | 1,084 (+1%) | 1,081 (0%) | 1,065 (-1%) | 1,058 (-2%) |
| November to March | 183 | 97 (-47%) | 93 (-49%) | 96 (-48%) | 96 (-48%) | 95 (-48%) | 95 (-48%) |
| April | 106 | 57 (-47%) | 57 (-46%) | 58 (-46%) | 58 (-46%) | 70 (-34%) | 70 (-34%) |
| May | 268 | 300 (+12%) | 368 (+37%) | 329 (+23%) | 329 (+23%) | 389 (+45%) | 389 (+45%) |
| June | 270 | 295 (+10%) | 341 (+27%) | 355 (+32%) | 355 (+32%) | 320 (+19%) | 318 (+18%) |
| July | 147 | 180 (+23%) | 118 (-20%) | 139 (-6%) | 138 (-6%) | 103 (-30%) | 100 (-32%) |
| August | 50 | 80 (+60%) | 40 (-19%) | 48 (-3%) | 48 (-4%) | 37 (-27%) | 36 (-29%) |
| the highest 1% of the days, mm in all | 1,586 | 1,613 (+2%) | 2,341 (+48%) | 2,160 (+36%) | 2,160 (+36%) | 2,335 (+47%) | 2,396 (+51%) |
| NSE of the days |  | 0.77 | 0.51 | 0.61 | 0.61 | 0.50 | 0.48 |
| KGE of the days |  | 0.86 | 0.59 | 0.67 | 0.67 | 0.59 | 0.58 |
| snow at the end of June, mm |  | 435 | 63 | 112 | 96 | 51 | 47 |
| sunlight on the basin in May, W/m2 |  | 291 | 309 | 287 | 287 | 318 | 320 |

- *The clock is worth the most.* E reads its weather three hours late. So DHSVM
  puts the light of noon on the map of the afternoon, and that of the afternoon
  on the map of the evening, when the sun stands low in the west. In May a
  tenth of the basin then gets less than 47% of the sunlight of flat ground and
  another tenth more than 146%. With the right clock and the same maps these
  are 77 and 100% (by hand, with the direct and the diffuse light split as
  DHSVM does it, and with its limit of 1,360 W/m2 for both together on a cell,
  `MakeLocalMetData.c:216-217`). The basin as a whole gets as much in April and
  May with either clock, within 2% (`sunlight.csv`). But on its dark slopes the
  snow stays: 435 mm are left at the end of June in the mean of the basin, and
  112 with the right clock. That spreads the melt over May, June and July much
  as at the gauge, for a wrong reason. With the right clock the NSE is 0.61 in
  place of 0.77. Without the maps the clock matters little: 0.51 with the late
  one and 0.48 with the right one.
- *The maps come next.* PNNL's program gives the light on a square metre of the
  slope, and DHSVM counts light, snow and water by the square metre of the map.
  The program also turns each slope that faces west by 43 degrees, looks for a
  ridge not far enough, and cuts off the decimals
  (`terrain_shading_2026_12_30.md`, for the water year 1971). So the basin as a
  whole gets a tenth less sunlight in May than flat ground would, and its snow
  stays longer. With these places mended the same program makes maps that keep
  the light (`MENDED` in `t23_runs.py`), and the NSE falls from 0.61 to 0.50.
- *The old snow hardly matters for the days.* The first state of the example
  has 77 mm of it. In E it grows to 439 mm, on 3% of the basin, high and steep
  cells, with 46 m of water in one of them (by hand, from DHSVM's
  `Snow.State`). The map of 2002 has ice and lasting snow on 0.8%. That is the
  clock, too: with the right one 55 mm are left at the end.
- *Nothing else sets E apart from D.* With all three put right and without the
  maps it is D again: 1,058 and 1,060 mm a year, and an NSE of 0.48 for both.
  So PNNL's own network does not matter here.

With all three put right, terrain shading is worth little for this flow. In the
mean of the 22 years May is the same without it, within 0.1%, the highest 1% of
the days have 2.6% more and the year 0.6% less, and the NSE is 0.48 in place of
0.50 (`shading.csv`, `fit.csv`). Single years differ by more: the year has 0.3
to 1.5% less, May between 3% less and 4% more, and the largest day between 8%
less and 11% more (by hand, from the files of the days). Day by day the two
runs have an NSE of 0.997 against each other (by hand). In 1971 it is much the
same, also with maps that owe nothing to PNNL's programs
(`terrain_shading_2026_12_30.md`): what one slope lacks in light another has.
Inside the basin that does not hold: at a reach of 30 km2 November to March of
1971 has 8 to 10% less without it, and 28% of the reaches that drain 1 to 10
km2 have over 20% more or less in May (the same record). A small basin can face
one way as a whole. Then it depends on which way: Camp Branch, 3.4 km2 that
face southeast, has 2% more flow in a year without it, and with the light
turned as if it faced north 3 to 5% less (the same record). The 4 to 7% more
flow in a year without the shading that this repository gave so far
(`check_report_2026_12_29.md`) come from the late clock and the old snow.

So the good fit of PNNL's example does not show that its values are right, nor
that terrain shading is what this package lacks most here. With its mistakes
put right its snow melts too fast beside the gauge, with terrain shading and
without it. With it May has 45% too much water, the highest 1% of the days 47%,
and July 30% too little. These runs do not say why. Whether PNNL set the values
of the example with these maps and this clock is not known.

**Terrain shading with the default values.** Every case of this package goes
without terrain shading, so A, B, C and F do too. A and C do not show such a
fast melt: they have too little snow, and their flow is too low in every month
from April to August. A review of this record gave C the maps of PNNL's
example, and its days did not get better. That was done again here, and with
two sets of maps that keep the light as well, for C in all years and for A in
six. PNNL's programs make the first when their faults are mended, as for E
above (`C_right_maps`, `A_right_maps`). The second owes nothing to them:
`own_maps` in `terrain_shading.py` makes it from the DEM (`C_own_maps`,
`A_own_maps`).

| mm a year | gauge | C | with the mended maps | with maps from the DEM | with PNNL's maps | gauge, 1998 to 2003 | A | with the mended maps | with maps from the DEM |
|---|---|---|---|---|---|---|---|---|---|
| run |  | `C` | `C_right_maps` | `C_own_maps` | `C_pnnl_maps` |  | `A` | `A_right_maps` | `A_own_maps` |
| year | 1,076 | 636 (-41%) | 645 (-40%) | 641 (-40%) | 653 (-39%) | 1,090 | 723 (-34%) | 725 (-33%) | 724 (-34%) |
| May | 268 | 106 (-60%) | 115 (-57%) | 114 (-57%) | 96 (-64%) | 249 | 137 (-45%) | 144 (-42%) | 143 (-42%) |
| June | 270 | 206 (-24%) | 207 (-23%) | 206 (-24%) | 197 (-27%) | 308 | 158 (-49%) | 157 (-49%) | 156 (-49%) |
| July | 147 | 110 (-25%) | 110 (-25%) | 108 (-26%) | 131 (-10%) | 169 | 72 (-57%) | 68 (-59%) | 68 (-60%) |
| the highest 1% of the days, mm in all | 1,586 | 1,136 (-28%) | 1,134 (-29%) | 1,133 (-29%) | 1,033 (-35%) | 433 | 247 (-43%) | 254 (-41%) | 254 (-41%) |
| evaporates |  | 683 | 673 | 677 | 665 |  | 546 | 543 | 545 |
| snow at the end of May, mm |  | 331 | 327 | 325 | 378 |  | 172 | 163 | 163 |
| NSE of the days |  | 0.51 | 0.53 | 0.53 | 0.47 |  | 0.48 | 0.49 | 0.48 |
| KGE of the days |  | 0.43 | 0.44 | 0.44 | 0.41 |  | 0.37 | 0.37 | 0.37 |

- *With maps that keep the light* little changes. Without maps C has 0.8% less
  flow in a year than with those from the DEM (0.4 to 1.4% in single years),
  because about as much more evaporates, and 6.8% less in May. The highest 1%
  of the days change by 0.2%, and the NSE is 0.51 in place of 0.53. Without
  maps A has, in its six years, 0.1% less flow in a year, 4.2% less in May and
  2.8% less on the highest 1% of the days, and its NSE is the same within
  0.001.
- *Against the mended maps* it is a little more: 1.4% of a year in C and 0.3%
  in A, and 7.1 and 4.5% in May. The numbers against the maps from the DEM are
  the better ones, because the mended maps are too dark at sunrise and sunset.
  PNNL's second program takes the mean of three hourly maps, and an hour
  without sun is a dark one among them. But the sunlight of the weather is a
  mean of the three hours too, with the dark one in it, so that hour is taken
  off twice (`terrain_shading_2026_12_30.md`). In the mean of the 22 years the
  basin of C gets 206.3 W/m2 of sunlight with the maps from the DEM, 203.5 with
  the mended ones and 203.0 without maps (`sunlight.csv`). The first is the
  most, because the basin as a whole falls to the south, by 2 degrees (by
  hand). For the days it hardly matters which of the two C has: those with one
  set against those with the other have an NSE of more than 0.999 (by hand).
- *With PNNL's maps* the snow of C stays longer, as that of the example does.
  May has 10% less flow with them, July 19% more and the highest 1% of the days
  9% less, and the NSE falls to 0.47. In the water years 1992 to 2003, which
  the review took, it is 0.50 in place of 0.54, as it was there. The example as
  it is loses more with these maps, 18% in May and 31% on the highest days.
  That is its late clock: with the right one it loses 15 and 10%.

So what A and C lack is not terrain shading.

![The days sorted by their flow, and the months](chiwawa_gauge_2026_12_30/flow_shares.png)

*a: on what share of the 8,036 days the flow was at least so large. b: the mean
flow of each month, from October on. c: the same less that of the gauge.*

## Where the water goes

From `water.csv` and `evaporation.csv` (*run*). DHSVM counts apart what leaves
the snow for the air; here it is part of what evaporates.

| mm a year | A | C | D | E | B, 1998 to 2003 |
|---|---|---|---|---|---|
| precipitation | 1,288 | 1,325 | 1,325 | 1,325 | 1,250 |
| evaporates | 559 | 683 | 256 | 219 | 219 |
| by the trees | 325 | 405 | 12 | 16 | 8 |
| by what grows below them | 17 | 10 | 177 | 152 | 161 |
| off wet leaves | 143 | 181 | 59 | 44 | 44 |
| from the soil | 11 | 9 | 0 | 0 | 0 |
| from the snow | 64 | 78 | 8 | 7 | 6 |
| flows off | 719 | 636 | 1,060 | 1,085 | 1,041 |
| stays in the snow, the soil and the ground | 9 | 7 | 9 | 20 | -10 |
| **precipitation less the measured flow** | 211 | 248 | 248 | 248 | 159 |

The last line needs no model. It is what the weather and the gauge leave to
evaporate, and it is too little to be true. (The 211 mm of A are of the
precipitation that DHSVM counted, 1,287.6 mm. With that of AORC itself, 1,288.4
mm, they are the 212 mm of the next part.) In 1999 less precipitation is in
AORC and in PNNL's weather than the gauge measured as flow: 151 and 104 mm
less.

**Which of the defaults evaporate so much** was asked with four short runs,
before the flow was compared: C for the water year 1992 with the values of
PNNL's example in one place each (`single_values.csv`).

| C, 1992, with | trees | below them | wet leaves | soil | snow | all, mm |
|---|---|---|---|---|---|---|
| the defaults | 443 | 11 | 184 | 14 | 69 | 720 |
| PNNL's soil | 361 | 12 | 184 | 13 | 69 | 638 |
| the least resistance of PNNL's trees, 666 s/m | 219 | 34 | 185 | 14 | 69 | 519 |
| the share of the ground under PNNL's trees, 15% | 104 | 215 | 62 | 14 | 16 | 412 |
| PNNL's vegetation | 14 | 293 | 67 | 0 | 7 | 381 |
| all of PNNL's values (run D) | 12 | 243 | 64 | 0 | 6 | 326 |

It is the trees: how much of the ground they cover, and how far they open
their leaves. The soil matters less. The default least resistance of evergreen
forest is that of the Noah land surface model, 140 s/m, against 666 in PNNL's
example and 680 in a study with DHSVM in a forest of conifers in Idaho (Du et
al. 2014, table II, *reported*). Three stands of ponderosa pine in a dry part
of central Oregon transpired 100 to 112 mm in a growing season (Irvine et al.
2004, abstract, *reported*), and the trees of A 325 mm in a year. But those
stands have a leaf area of 0.9 to 2.8, and the trees of A one of 4, so that
says little.

**What evaporates in such a basin** is known from its neighbours only:

- 424 and 485 mm a year in the watershed models of the USGS for the Naches and
  the upper Yakima, further south on the same slope of the Cascades
  (SIR 2007-5007, table 2, *reported*);
- 580 mm in a model of the Entiat Experimental Forest, a forest of pine and
  Douglas fir in the next valley to the east, before it burned in 1970 (Bowles
  et al. 1975, p. 33, *reported*). That is rather an upper limit: in this model
  as much evaporates in every month as two evaporation pans elsewhere and the
  temperature would allow (pp. 10 and 33), and its authors expect less than
  that in late summer. The model was fitted to the flow of the three basins of
  the forest, and nothing else tested it. So the balance of that forest is no
  second witness: 710 mm of precipitation less the 108 to 181 mm that ran off
  (pp. 4 and 5) are 529 to 602 mm (by hand), but the 710 mm are what the
  authors estimated for the area, and not measured. Seibert et al. (2010, p.
  380) give 580 mm of precipitation. That is one gauge at 920 m, low in basins
  that go up to 2,164 m, and no mean of them.

So A, with 559 mm, is above the two basins of the USGS and close to what is
rather the upper limit of the Entiat forest. C, with 683 mm, is above all of
them. PNNL's values, with 219 to 256 mm, are far below.

**What else could the gap come from?** From nothing that is large enough:

- *The gauge.* The USGS calls its record good, and the estimated days fair
  (*reported*, USGS 2001). Good means that about 95% of the days are within
  10% of the true flow (*reported*, USGS 2005). If a tenth of what it measured
  had not been there, in every year, 320 mm would be left in place of 212.
- *Glaciers.* The map of 2002 has ice and lasting snow on 0.8% of the basin
  (`values.csv`). The glaciers of the North Cascades lost 0.53 m of water a
  year from 1984 to 2013 (*reported*, Pelto). Over the basin that is 4 mm a
  year.
- *Water that stayed.* The snow, the soil and the ground of A hold 193 mm more
  at the end of the 22 years than at their beginning, 9 mm a year. Half of that
  is from the storm of the last days of September 2013.
- *Water that leaves below the ground* does not pass the gauge. If there is
  any, even less is left to evaporate, and the gap is larger.

## How much precipitation is missing, and where

![Mean precipitation of PRISM and of AORC](chiwawa_gauge_2026_12_30/precipitation_map.png)

*The cells of AORC that hold a part of the basin. a and b: the oldest and the
newest mean of PRISM. c: AORC in the years of the runs. d: c in percent of b.
The triangles are the three snow stations.*

The gauge says that AORC has too little precipitation, but not how much is
missing. PRISM maps the mean precipitation of the United States from stations
and the shape of the land (Daly et al. 2008, *reported*). It makes a new mean
of 30 years every ten years, and on this basin they do not agree. The EPA has
them for small catchments. `t23_prism.py` sets the oldest and the newest of
three beside AORC in every cell (`prism.csv`, `prism_places.csv`). In the 20
catchments that were asked for, what it takes as the newest is what the EPA's
service StreamCat gives (by hand). The middle one was read from that service
through a web tool (*reported*). All of this was written into the issue before
any flow was compared.

| mm a year | PRISM, 1971 to 2000 | PRISM, 1981 to 2010 | PRISM, 1991 to 2020 | AORC, 1992 to 2013 |
|---|---|---|---|---|
| the basin | 1,603 | 1,305 | 1,398 | 1,288 |
| AORC in % of it | 80 | 99 | 92 | |
| it less the measured flow | 526 | 229 | 322 | 212 |
| north of 48.08 degrees, just above Trinity: 24% of the basin | 1,880 | 1,788 | 1,795 | 1,877 |
| the rest | 1,516 | 1,149 | 1,274 | 1,105 |
| at Trinity, measured about 1,600 | 1,601, 1,782 | 1,001, 1,259 | 1,314, 1,483 | 952 |
| at Lyman Lake, measured 2,005 | 2,096 | 2,028 | 2,049 | 2,181 |
| at Pope Ridge, measured 878 | 905, 946 | 872, 900 | 903, 936 | 810 |

What the stations measured is their mean of 1991 to 2020 (by hand), which for
Trinity is an estimate, see below. A station that stands on the border of two
catchments has both. In the column of the middle map the two parts of the basin
are what lies above the meeting of the two rivers at Trinity, 24% of the basin
too, and the rest (by hand).

- *AORC is as low as the lowest map because it is made with it.* Until 2009
  its sums of a month are those of the grid of Livneh et al. (2015). From 2010
  to 2015 only the mean of these six years, for each month of the calendar, is
  brought to the level of that grid. The grid is scaled to PRISM's mean of 1981
  to 2010, and the same mean brings it to the finer cells of AORC (Fall et al.
  2023, sections 2.2, 2.4.1 and 2.4.2, *reported*). PNNL's 13 tables run from
  1950 to 2013, as the grid does, and have 1,313 mm in 1981 to 2010 (by hand,
  each cell with the table nearest to it). So the two weathers of this test are
  not two witnesses.
- *The one station in the basin speaks for the highest map.* Trinity began in
  August 2010, so the lowest map could hardly know it. In the nine whole years
  from 2011 to 2019 it measured 1,664 mm a year. By the years of Lyman Lake,
  Pope Ridge and Stevens Pass that is about 1,600 mm in 1981 to 2010 and in
  1991 to 2020 alike (1,570 to 1,670, by hand). At Lyman Lake and Pope Ridge
  all three maps are within 3% of what was measured in the years of each that
  the station has (by hand, in the catchment that the station lies in).
- *So AORC lacks 110 mm a year by the newest map and 315 mm by the oldest.*
  These are the differences to two maps, and no bounds of the truth. By the
  newest map 322 mm are left to evaporate, less than any of the neighbours has,
  and by the oldest 526. With the 529 to 602 mm of the Entiat forest, rather an
  upper limit, AORC would lack 317 to 390 mm. The maps can be too low, too: in
  wind a gauge catches less snow than falls, often by 20 to 50% (Rasmussen et
  al. 2012, p. 811, *reported*), and PRISM does not make up for that (Daly et
  al. 2021, p. 1981, of its daily maps, *reported*). The flow is not exact
  either: were it a tenth more or less than the gauge has, the 526 mm would be
  419 or 634 mm.
- *AORC has the precipitation of the crest, and loses it too fast in the
  valley behind.* North of Trinity it has as much as PRISM, whichever map is
  taken, and in the rest 73%, 96% or 87% of it.

The years are not quite the same, but that matters little. At Lyman Lake and
Pope Ridge the water years 1992 to 2013 have the same mean as 1991 to 2020
within 0.4% (by hand). The mean of 1971 to 2000 may be 1.5% too high for the
22 years, by NOAA's monthly grid nClimGrid (by hand).

nClimGrid itself cannot mend AORC here. It has 1,115 mm a year on the basin in
the 22 years, only 39 mm more than what left it as flow (by hand:
`nclimgrid_prcp.nc` of 2026-12-07 in NOAA's store `noaa-nclimgrid-monthly-pds`,
each cell by its share of the basin).

That maps made from gauges are weak in mountains is known. In the western
United States they differ from each other by 5 to 60% of the precipitation,
most of all in dry places and in the lee of mountains, and by the flow of
rivers their true mistakes are likely to be larger (Henn et al. 2018, abstract,
*reported*). Weather models agree better with the flow of rivers in mountains
(Lundquist et al. 2019, abstract, *reported*).

## The snow stations

Three SNOTEL stations of the NRCS measure precipitation and snow. Trinity lies
in the basin, Lyman Lake north of it and Pope Ridge east of it. Their days
come from NOAA's GHCN-Daily (Menne et al. 2012), which has them in full. Its
sums of the precipitation and its largest snow of all 47 station years are
those of the NRCS to the tenth of an inch (by hand, against the yearly numbers
of the NRCS read through a web tool). NOAA's checks doubt ten of the days
(`station_flags.csv`). They stay in the sums, because these gauges add up: at
Lyman Lake 165 mm are written on February 25, 1992, after two weeks in which
the gauge moved little and the snow grew by 190 mm.

**Precipitation**, mm a year, in the years for which a station has every day
(`station_rain.csv`):

| | years | measured | AORC in its cell | PNNL's nearest table |
|---|---|---|---|---|
| Trinity, 893 m | 3 | 1,788 | 1,067 (-40%) | 1,719 (-4%) |
| from November to March | | 1,263 | 732 (-42%) | 1,128 (-11%) |
| Lyman Lake, 1,823 m | 22 | 1,998 | 2,181 (+9%) | 2,250 (+13%) |
| from November to March | | 1,375 | 1,514 (+10%) | 1,561 (+14%) |
| Pope Ridge, 1,094 m | 22 | 879 | 810 (-8%) | 995 (+13%) |
| from November to March | | 649 | 608 (-6%) | 721 (+11%) |

The table for Pope Ridge lies 11.6 km away, those of the other two 2.2 and
4.7 km (`nearest_tables.csv`).

**Snow at Trinity**, water equivalent at the end of the day
(`station_snow.csv`, `trinity_days.csv`):

| | largest, mm | on | gone on |
|---|---|---|---|
| **2011**, measured | 1,001 | March 30 | June 1 |
| A | 311 (-69%) | March 26 | May 9 |
| C | 540 (-46%) | March 24 | May 15 |
| D | 984 (-2%) | March 25 | May 26 |
| **2012**, measured | 1,110 | April 9 | May 30 |
| A | 300 (-73%) | April 1 | April 28 |
| C | 648 (-42%) | March 27 | May 13 |
| D | 1,082 (-2%) | March 28 | May 17 |
| **2013**, measured | 742 | March 22 | May 12 |
| A | 184 (-75%) | January 29 | April 3 |
| C | 287 (-61%) | February 28 | April 11 |
| D | 668 (-10%) | March 29 | May 6 |

D has the snow of the station, within 10%, from a weather that has the
precipitation of the station within 4%. A and C are no such test. The snow of
a SNOTEL station lies in a clearing as a rule, and the cell of Trinity is
evergreen forest in the map, with trees over 95% of the ground. They hold back
part of the snow, and it goes into the air from there. So C, with the weather
of D, has only half of the snow. A has the same trees, but 40% less
precipitation than the station and a warmer winter, and keeps a quarter to a
third of it.

## What this says

**Where the third is that A lacks.** In a year 357 mm are missing. By the
balance they are the precipitation that AORC lacks, and what A evaporates too
much; 9 mm stay in the ground. How they divide depends on what evaporates in
truth, and that is not known (by hand, from the numbers above):

| if this much evaporates, mm a year | because | AORC lacks | A evaporates too much |
|---|---|---|---|
| 322 | PRISM's mean of 1991 to 2020 less the gauge | 110 | 238 |
| 424 | the USGS has it for the Naches | 212 | 135 |
| 485 | the USGS has it for the upper Yakima | 273 | 74 |
| 526 | PRISM's mean of 1971 to 2000 less the gauge | 314 | 33 |
| 580 | a model of the Entiat forest has it, rather an upper limit | 368 | -21 |
| 529 to 602 | the precipitation of the Entiat forest less its runoff, to which that model was fitted | 317 to 390 | 30 to -43 |

By each line but the first the larger part of the gap is precipitation that is
missing: three fifths to three quarters of it if the basins of the USGS are the
guide. With the numbers of the Entiat forest it would be nine tenths to all of
it, and the trees of A would use no more than such a forest does, or hardly
more. But they are rather an upper limit, and the two lines of that forest are
one piece of evidence, not two (above). What is missing would mostly run off.
In the 22 years of A a year with 100 mm more precipitation has 8 mm more that
evaporates, and in C 15 mm (by hand, a straight line through the years of
`water.csv`).

**The open questions of PLAN.md that named this task.**

- *The default values of vegetation and soil.* They evaporate more than the
  gauge leaves, with both weathers, and with PNNL's more than any of the
  neighbours. It is the conifers that do so: they cover 95% of a cell, and
  their least resistance is low. The gauge does not tell which of the two is
  wrong, nor by how much, because the precipitation is known less well than
  that. PNNL's values are no way out. They put trees on 15% of a basin that is
  three quarters forest, and evaporate 219 to 256 mm.
- *The wind of AORC.* DHSVM takes the wind at 10 m for that at 36 m. Brought to
  36 m it is 1.2 times as much and takes 2.5% from the flow of a year
  (`leaf_area_2026_12_29.md`), so the gap would be larger. Beside a gap of a
  third the gauge cannot judge that.
- *The terrain of AORC from 2016 on* is not touched by these years.

**What a user should do before the flow of a basin like this is believed.**

1. Where there is a gauge, begin with it. Take its mean flow from the
   precipitation of the same years, and take many of them: 31,557.6 times the
   flow in m3/s over the area in km2 is mm a year. What is left has to be what
   a forest there evaporates. Here that alone shows the mistake, before any
   run.
2. Set the precipitation of the case beside PRISM's newest mean, that of 1991
   to 2020. The EPA has it for every small catchment, and `t23_prism.py` shows
   how. The mean of 1981 to 2010 is no test: AORC is made with it until 2015,
   and has 99% of it here. One year is not enough for that either: the 22 years
   of AORC lie between 735 and 1,751 mm. By the newest map alone nobody would
   see much, since AORC has 92% of it. Where the maps do not agree with each
   other, a station has to decide.
3. Ask a station that lies in the basin. On the crest, at Lyman Lake, AORC has
   9% more than was measured, and in the valley behind it, at Trinity, 40%
   less. Where AORC is wrong, give the case the weather of stations, each with
   all six variables, or a grid of your own, such as AORC with another
   precipitation (`forcing.form`).
4. Give the run two years to warm up, or more. After one year 0.1 to 0.9% of
   the flow of the next one were missing here, and after two less than 0.1%.

**What would help most** is outside this task: the precipitation of AORC times
a map, which DHSVM can read (`Precipitation Multiplier Map`), and a least
resistance and a cover of the conifers from what was measured for such forests.
Terrain shading, which DHSVM reads from maps too, is worth less here than it
seemed. PLAN.md, section 7, has all three.

## The check report with the gauge

The last point of the issue asks for a page of `casewright report` with a gauge
on it. `t23_report.py` makes it: run A for the water year 2013, after a run of
2012 that begins cold. The page is `docs/reports/chiwawa_gauge.html`, 0.65 MB.
2013 was chosen before any flow was compared, because its measured flow is the
nearest to the mean of the 22 years.

The script asks of the page what `t19_report.py` asks of every page
(`check_report_2026_12_29.md`), and all of that is met. 19 of its checks are
passed, none is not passed, and three are "not done": PNNL's map ends at the
edge of the basin, the flow has no limit, and the area at which the channels
begin, PNNL's 0.405 km2, just fails the constant drop test. That alone does not
make it wrong (`constant_drop_2026_12_31.md`). `report_again.py` finds each of
the 7,790 numbers again. What the page says of the gauge is also what
`t23_gauge.py` finds from the same run:

| 2013, without the first 5 days | the page | the same run by `t23_gauge.py` | run A of this record |
|---|---|---|---|
| all | -46.82% | -46.824% | -46.68% |
| November to March | -0.10% | -0.096% | +0.51% |
| a low day | -22.90% | -22.895% | -22.76% |
| the highest 1% of the days | -61.63% | -61.630% | -61.62% |
| daily NSE | 0.2244 | 0.22441 | 0.2247 |

*Run A is not the same run.* It comes to 2013 from 2008 on and this one from
2012, and it has 0.3% more flow, some of it in every month (by hand). The
script first asked for the numbers of A within 0.1 percentage points, and the
page missed that in three of them. It is criterion 6 once more: one year after
a cold start the last tenths of a percent are not there yet. Now the script
asks for the numbers of the same run and shows A beside them.

*The page that is there was made anew on 2027-01-01, at `71c3154`,* because the
package has had the name Forktail since that day, and a page has the name in
its header, in its terms and in its commands. The one before it is of
2026-12-31, at `ff832bd`. There the report had changed: in what it says of
terrain shading, with the drop test, and in the mass error of DHSVM. That is
0.007 mm of 1,250 mm here without the rounding of its sums, and 0.209 mm with
it (`mass_error_2026_12_31.md`). Each time both years were built and run again,
on 2027-01-01 with data that were fetched anew. The input of DHSVM is that of
the first page, byte for byte, but for a comment in `INPUT` and the name of the
package in its first line. What DHSVM wrote is the same as well. On 2026-12-31
all of it was compared, and on 2027-01-01 the flow, the balance and the state
between the years. So the table above did not change. Both times the two years
ran at once: the second began with a copy of the state that the first had left
on 2026-12-30, and the first left the same four files again.

*The first try showed two gaps in `report_again.py`,* the second program of
T19. It had never had a gauge with days, and set one step of 3 h beside a whole
day. And it did not know that DHSVM begins with the wilting point where a root
zone is drier than that (`InitModelState.c:334-338`, *source*), 0.04 mm in this
case. The page was right in both. With that water the program finds DHSVM's
first storage to its last digit, 624.615 mm. The page of Chiwawa that is there
already was made and checked once more with the mended program. It still meets
every criterion of T19 (`t19_report.py none WORK chiwawa`). A review found a
third gap later: the program looked for a number in each year of the run, also
in one in which the gauge has no day yet. Neither page has such a year, and the
program as it is now finds all numbers of both again.

*Two things on the page are for a later task* (PLAN.md, section 7). Its first
line says in bold that nothing is out of order, and the table below that the
flow is 47% too low. A report checks how a case was made, and a gauge has no
limit unless the user gives one. And part 4 lists the 865 cells of AORC one by
one, which is half of the page.

## What this does not show

- *How much rain is right.* PRISM is a map and not a measurement. Its three
  means differ by 300 mm a year here, and only one station can test them. The
  days on which the precipitation is missing are not known from it either.
- *Whether a value of the soil or of a plant is right.* A flow is the sum of
  what all of them do, and of the weather. Two mistakes can cancel, as they do
  in B, D and E. No default was changed after this, and none should be because
  of it.
- *Which part of the gap is whose.* The table above divides it by what others
  found elsewhere.
- *What terrain shading does inside the basin with the default values.* These
  runs give the flow at the outlet alone.
- *Why the snow of D melts so fast.* The gauge says that it does, and that
  PNNL's example is slower only because of what is wrong in it. The reason can
  lie in the weather, in the values, or in how DHSVM melts snow.
- *Any other basin.* AORC is too low here, in the lee of the crest of the
  Cascades, between 1992 and 2013. Whether it is so elsewhere has to be asked
  there. At Camp Branch in North Carolina it is not. There the three means of
  PRISM agree, with 1,667, 1,709 and 1,657 mm a year, and AORC has 1,721 mm in
  1981 to 2010 (by hand).
- *Any other years.* From 2016 on AORC stands on another terrain and is made in
  another way (`aorc_2026_12_27.md`). Its precipitation is then no longer held
  to a climate (Fall et al. 2023, sections 2.4.1.3 and 3.3.1, *reported*), and
  in the two mountain basins that were looked at it is not what it was. In the
  cell of Trinity it has 60% of what the station measured in 2011 to 2015, 75%
  in 2016 to 2019 and 102% in 2020 to 2024. At Camp Branch it has 98% of
  nClimGrid in 1980 to 2015 and 79% in 2016 to 2022; at the wet gauges near it
  95% of what they measured in 1985 to 2015 and 80% in 2016 to 2024
  (Highlands), 103% and 90% (Coweeta). In the drier valleys it does not fall
  like that: 99% and 96% (Murphy), 100% and 102% (Cullowhee), 100% and 119%
  (Franklin). These are calendar years, and all of this is by hand, from
  GHCN-Daily and AORC by GDAL. So years of AORC before and after 2016 should
  not be compared where such a step matters, for instance before and after a
  fire.
- *Winter days.* 39% of the days from November to March are estimates of the
  USGS. The tables give the days that were measured apart.
- *Days to the hour.* For a part of the year a day of the gauge begins an hour
  earlier than one of the runs.
- *A calibrated model.* Sun et al. (2018) calibrated DHSVM here and reached a
  daily NSE of 0.86 for 1998 to 2003 and 0.79 for 1993 to 1998 (*reported*).
  PNNL ran it here for 2011 to 2014 with the weather of the station at Trinity
  and of one near Plain, with an NSE of 0.81 and a mass balance error of -2.8%
  (Wigmosta et al. 2015, *reported*). None of these runs is calibrated, and
  none is meant to compete with that.

## How to run it again

The heads of the scripts name the programs, the folders and the variables that
they need. Everything they read is public. With four runs side by side `run`
takes 11 hours, with the eleven runs that were added; it can be stopped and
given again. PNNL's programs, mended, need gcc. `run C_cover` alone takes about
7 minutes, and what it prints has to be in its row of `runs.csv`. The three
programs that compare need neither DHSVM nor a network, only the files of the
days in this folder.

```bash
# the data: the gauge, the snow stations and AORC
python scripts/acceptance/t23_runs.py fetch
# the builds, wader and DHSVM: criteria 2, 4 and 5
python scripts/acceptance/t23_runs.py run
python scripts/acceptance/t23_runs.py again
python scripts/acceptance/t23_runs.py holes
# the files of the days: criterion 1
python scripts/acceptance/t23_runs.py days FOLDER
# every table: criteria 3 and 6
python scripts/acceptance/t23_gauge.py FOLDER
# the same by a second program: criterion 7
python scripts/acceptance/t23_again.py FOLDER
# AORC beside PRISM; needs py7zr and pyarrow, and fetches 633 MB
python scripts/acceptance/t23_prism.py FOLDER
# the four figures
python scripts/acceptance/t23_figures.py FOLDER
# the check report with the gauge on it, about an hour
python scripts/acceptance/t23_report.py --browser CHROMIUM --reports docs/reports
# criterion 8
python -m pytest tests/test_t23_gauge.py
```

## Sources

What the papers and reports say was read through a web tool, in full or, where
that is said, in the abstract. It was not computed here, and the text calls it
*reported*.

- Bowles, D.S., Riley, J.P., Shih, G.B. (1975), An Application of the Utah
  State University Watershed Simulation Model to the Entiat Experimental
  Watershed, Washington State. Utah Water Research Laboratory,
  <https://digitalcommons.usu.edu/water_rep/583>.
- Daly, C., Halbleib, M., Smith, J.I., Gibson, W.P., Doggett, M.K., Taylor,
  G.H., Curtis, J., Pasteris, P.P. (2008), Physiographically sensitive mapping
  of climatological temperature and precipitation across the conterminous
  United States. International Journal of Climatology 28, 2031-2064,
  doi:10.1002/joc.1688 (abstract).
- Daly, C., Doggett, M.K., Smith, J.I., Olson, K.V., Halbleib, M.D., Dimcovic,
  Z., Keon, D., Loiselle, R.A., Steinberg, B., Ryan, A.D., Pancake, C.M.,
  Kaspar, E.M. (2021), Challenges in observation-based mapping of daily
  precipitation across the conterminous United States. Journal of Atmospheric
  and Oceanic Technology 38, 1979-1992, doi:10.1175/JTECH-D-21-0054.1.
- Du, E., Link, T.E., Gravelle, J.A., Hubbart, J.A. (2014), Validation and
  sensitivity test of the distributed hydrology soil-vegetation model (DHSVM)
  in a forested mountain watershed. Hydrological Processes 28, 6196-6210,
  doi:10.1002/hyp.10110.
- Fall, G., Kitzmiller, D., Pavlovic, S., Zhang, Z., Patrick, N., St. Laurent,
  M., Trypaluk, C., Wu, W., Miller, D. (2023), The Office of Water Prediction's
  Analysis of Record for Calibration, version 1.1: Dataset description and
  precipitation evaluation. Journal of the American Water Resources Association
  59(6), doi:10.1111/1752-1688.13143.
- Gupta, H.V., Kling, H., Yilmaz, K.K., Martinez, G.F. (2009), Decomposition of
  the mean squared error and NSE performance criteria: Implications for
  improving hydrological modelling. Journal of Hydrology 377, 80-91,
  doi:10.1016/j.jhydrol.2009.08.003.
- Henn, B., Newman, A.J., Livneh, B., Daly, C., Lundquist, J.D. (2018), An
  assessment of differences in gridded precipitation datasets in complex
  terrain. Journal of Hydrology 556, 1205-1219,
  doi:10.1016/j.jhydrol.2017.03.008 (abstract).
- Irvine, J., Law, B.E., Kurpius, M.R., Anthoni, P.M., Moore, D., Schwarz, P.A.
  (2004), Age-related changes in ecosystem structure and function and effects
  on water and carbon exchange in ponderosa pine. Tree Physiology 24(7),
  753-763, doi:10.1093/treephys/24.7.753 (abstract).
- Livneh, B., Bohn, T.J., Pierce, D.W., Munoz-Arriola, F., Nijssen, B., Vose,
  R., Cayan, D.R., Brekke, L. (2015), A spatially comprehensive,
  hydrometeorological data set for Mexico, the U.S., and Southern Canada
  1950-2013. Scientific Data 2, 150042, doi:10.1038/sdata.2015.42. Sun et al.
  name an older one (2013) as the source of their weather, but the tables of
  PNNL's example have the years of this one.
- Lundquist, J., Abel, M.R., Gutmann, E., Kapnick, S. (2019), Our skill in
  modeling mountain rain and snow is bypassing the skill of our observational
  networks. Bulletin of the American Meteorological Society 100(12),
  2473-2490, doi:10.1175/BAMS-D-19-0001.1 (abstract).
- McKay, L., Bondelid, T., Dewald, T., Johnston, J., Moore, R., Rea, A.
  (2012), NHDPlus Version 2: User Guide. U.S. Environmental Protection Agency;
  the data in <https://dmap-data-commons-ow.s3.amazonaws.com/NHDPlusV21/>,
  addresses and checksums in `sources.csv`. It names PRISM (1971 to 2000) as
  the source of the precipitation and the temperature.
- U.S. Environmental Protection Agency, StreamCat: PRISM's means of 1981 to
  2010 and of 1991 to 2020 for the catchments of NHDPlus Version 2. The newer
  one is in the file for Washington of 2026-11-19 (address and checksum in
  `sources.csv`), the older one was read on 2026-12-30 from the service, as
  <https://api.epa.gov/StreamCat/streams/metrics?name=precip8110,precip9120&areaOfInterest=ws,cat&comid=23080732,23081706,23080822,23074297,23208142,23208618>.
- Menne, M.J., Durre, I., Vose, R.S., Gleason, B.E., Houston, T.G. (2012), An
  overview of the Global Historical Climatology Network-Daily database.
  Journal of Atmospheric and Oceanic Technology 29, 897-910,
  doi:10.1175/JTECH-D-11-00103.1 (named by NOAA; not read). The data are
  version 3 (Menne, M.J., et al., doi:10.7289/V5D21VHZ), read on 2026-12-30
  from <https://noaa-ghcn-pds.s3.amazonaws.com/>.
- Pelto, M.S., North Cascade Glacier Mass Balance,
  <https://glaciers.nichols.edu/north-cascade-glacier-mass-balance/>, read on
  2026-12-30.
- PRISM Group, Oregon State University, <https://prism.oregonstate.edu>: the
  three means of 30 years, accessed 2026-12-30 through the two data sets of the
  EPA that are named here.
- Rasmussen, R., Baker, B., Kochendorfer, J., Meyers, T., Landolt, S.,
  Fischer, A.P., Black, J., Theriault, J.M., Kucera, P., Gochis, D., Smith, C.,
  Nitu, R., Hall, M., Ikeda, K., Gutmann, E. (2012), How well are we measuring
  snow: The NOAA/FAA/NCAR winter precipitation test bed. Bulletin of the
  American Meteorological Society 93(6), 811-829,
  doi:10.1175/BAMS-D-11-00052.1.
- Seibert, J., McDonnell, J.J., Woodsmith, R.D. (2010), Effects of wildfire on
  catchment runoff response: a modelling approach to detect changes in
  snow-dominated forested catchments. Hydrology Research 41(5), 378-390.
- Sun, N., Wigmosta, M.S., Zhou, T., Lundquist, J., Dickerson-Lange, S.E.,
  Cristea, N. (2018), Evaluating the functionality and streamflow impacts of
  explicitly modelling forest-snow interactions and canopy gaps in a
  distributed hydrologic model. Hydrological Processes 32(13), 2128-2140,
  doi:10.1002/hyp.13150.
- U.S. Geological Survey (2001), Water-Data Report, water year 2001, station
  12456500,
  <https://wa.water.usgs.gov/data/realtime/adr/2001/data/12456500.2001.sw.pdf>.
- U.S. Geological Survey (2005), Explanation of the records, Water-Data Report
  AK-05-1, <https://pubs.usgs.gov/wdr/2005/wdr-ak-05-1/explanrecordsw.php>.
- U.S. Geological Survey (2007), Estimates of ground-water recharge to the
  Yakima River Basin aquifer system, Washington, for predevelopment and current
  land-use and land-cover conditions. Scientific Investigations Report
  2007-5007, table 2, <https://pubs.usgs.gov/sir/2007/5007/table2.html>.
- Vose, R.S., Applequist, S., Squires, M., Durre, I., Menne, M.J., Williams,
  C.N., Fenimore, C., Gleason, K., Arndt, D. (2014), Improved historical
  temperature and precipitation time series for U.S. climate divisions.
  Journal of Applied Meteorology and Climatology 53(5), 1232-1251,
  doi:10.1175/JAMC-D-13-0248.1 (named by NOAA as the source of nClimGrid; not
  read).
- Wigmosta, M., Duan, Z., Coleman, A., Skaggs, R. (2015), Development of a
  Distributed Hydrology Model for Use in a Forest Restoration Decision Support
  Tool to Increase Snowpack in the Upper Columbia. Pacific Northwest National
  Laboratory, 16 October 2015,
  <https://www.co.chelan.wa.us/files/natural-resources/documents/PNNL_Final_Report_16Oct2015%20-%20lowres.pdf>.
