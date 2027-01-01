# Precipitation by the monthly totals of PRISM

A model needs the precipitation of every hour. By default Forktail takes it
from AORC. On request it also brings that precipitation to the monthly totals of
PRISM, a map that is made from many more rain gauges and, east of the Rocky
Mountains, from radar too. This page says what that does, shows it for the
Chiwawa River basin in Washington, and says where it helps and where it does
not.

**The scaled totals are those of PRISM. Which precipitation is closer to the
truth has to be seen at rain gauges, or from a measured flow.** The option is off
unless you switch it on. It is no calibration and takes the place of none.

## Three sources, four hourly precipitations

| source | from | one value for every | cells | since |
|---|---|---|---|---|
| AORC v1.1 | NOAA | hour | about 800 m | 1979 |
| NLDAS-2 | NASA | hour | about 12 km | 1979 |
| PRISM | Oregon State University | month | about 800 m | 1895 |

PRISM says how much fell in a month and not in which hours, so a model cannot
run with it alone. AORC and NLDAS-2 say in which hours it fell. So there are
three sources, and four precipitations that a model can run with: AORC, NLDAS-2,
AORC scaled to PRISM, and NLDAS-2 scaled to PRISM.

**An example with numbers.** In November 2021 AORC has 367 mm in the mean of the
Chiwawa basin, and PRISM has 426 mm. The factor of this month is 426 / 367 =
1.16. An hour with 5.0 mm becomes one with 5.8 mm, and an hour without rain
stays without. NLDAS-2 has 275 mm in that month, so its factor is 1.55. This is
the mean of the basin; Forktail takes a factor for every cell of the grid, and a
new one for every month.

## How to switch it on

```yaml
forcing:
  form: aorc
  monthly_precipitation: prism    # without this line: as_is
```

It works for AORC and for a grid of your own (`form: grid`), such as a file of
NLDAS-2. It does not for stations: what a gauge has measured is not changed.
Nothing but the precipitation changes. DHSVM has an option of its own with the
name PRISM: it stays `FALSE` in `INPUT`, because the precipitation is scaled
before DHSVM reads it.

The first build downloads a map of the conterminous United States for every
month, 60 MB each and 0.7 GB for a year. The maps stay in `case.cache_dir`, and
every other basin uses them again. PRISM sends a map twice in 24 hours to one
address on the internet, and then no more until they are over. Forktail fetches
a map once; if PRISM refuses, it says so, keeps what has come, and goes on from
there the next day.

The build says what it did, here for October and November 2012:

```text
forcing: the precipitation of AORC v1.1 is brought to the monthly sums of PRISM: 351.0 mm over the period become 520.5 in the mean of the basin (+48.3%), and the month that changes most is 2012-10, from 161.9 to 246.8 mm; 3 maps of PRISM, fetched on 2027-01-01 and kept in /home/you/chiwawa/cache
```

A third map is in it because the months of PRISM begin at 12:00 UTC on the last
day of the month before. The report has a table with the sum and the factor of
every month.

## The Chiwawa River basin

![Precipitation of the Chiwawa River basin, 2011 to 2024. (a) Annual
precipitation of AORC, NLDAS-2 and PRISM, and of AORC and NLDAS-2 scaled to
PRISM. (b) The same for the mean of every month. (c) Hourly precipitation of
AORC and NLDAS-2 in a storm of November 2021, original and scaled. (d) Ratio of
AORC, NLDAS-2 and PRISM to four rain gauges in and around the
basin.](./figures/precipitation.png)

| hourly precipitation | mm a year, 2011 to 2024 | share of PRISM | mm a year left after the measured flow, water years 2012 to 2024 |
|---|---|---|---|
| AORC | 1,308 | 85% | 269 |
| NLDAS-2 | 1,094 | 71% | 59 |
| AORC scaled to PRISM | 1,531 | 100% | 503 |
| NLDAS-2 scaled to PRISM | 1,532 | 100% | 503 |

Both scaled precipitations have the totals of PRISM. They are not the same: each
keeps the hours of its own source, and so its storms (c).

The last column asks a witness that knows nothing of any of these maps, the
gauge of the USGS at the outlet
([12456500](https://waterdata.usgs.gov/monitoring-location/USGS-12456500/)).
Over many years, what falls and does not flow away has to evaporate. In the
water years 2012 to 2024 the gauge had 1,019 mm a year, and models of the USGS
for two basins nearby have
[424 and 485 mm](https://pubs.usgs.gov/sir/2007/5007/table2.html) of
evaporation. So in these years the total of PRISM goes best with the flow, that
of AORC is low, and that of NLDAS-2 is much too low. The four rain gauges in (d)
say nearly the same, but PRISM is made with them, so for PRISM they are no test.

## Where it helps

79 rain gauges of the USGS are not among those that PRISM uses: none of its
stations lies within 2 km of them. For each of them the months of AORC in its
cell were held against what it had measured, as they are and scaled to PRISM.
This is how many gauges the scaled months are closer to:

| | 2011 to 2015 | 2016 to 2019 | 2020 to 2024 |
|---|---|---|---|
| South, mostly Georgia, the Carolinas and Tennessee | 36 of 40 | 13 of 42 | 17 of 37 |
| North, from Minnesota to Massachusetts | 9 of 11 | 9 of 19 | 15 of 20 |
| West of 100° W, half of them in Colorado | 4 of 11 | 8 of 9 | 8 of 11 |
| together | 49 of 62 | 30 of 70 | 40 of 68 |
| error of a month at the gauge in the middle, AORC | 15% | 10% | 11% |
| the same, AORC scaled to PRISM | 11% | 11% | 10% |

Outside the South these gauges measure from May to September only, so the table
says nothing of snow.

- **Until 2015** the scaled months are closer at four of five gauges, but not in
  the West.
- **From 2016 on** AORC is made from hourly maps of radar and gauges. In the
  South and the North it is closer to the gauges than before, in the West it is
  not. In the West, and since 2020 in the North, the scaled months are closer
  at most gauges.
- **In the South it depends on the place.** 17 of its 42 gauges stand within 60
  km of Atlanta. There AORC by itself is closer at 16 of 17 in 2016 to 2019 and
  at 11 of 15 since 2020, so leave the option off. At the others the two are
  about even: the scaled months are closer at 12 of 25 and at 13 of 22. Ask a
  gauge near your basin.
- **Since 2016 this may speak for AORC more than it should.** The gauges are not
  in PRISM's lists, but AORC may use them: it is made from maps of the National
  Weather Service, which gets the rain of most of these gauges as it falls.
- **None of the gauges of the West stands in Washington or Oregon.** What is
  known there is what the flow of the Chiwawa says above.
- **The step of AORC in 2016** gets smaller. From 2011 to 2015 to 2016 to 2019
  its ratio to a gauge changes by 5.8%, and that of the scaled months by 2.7%
  (50 gauges, the one in the middle). About 2020 AORC has no such step at these
  gauges, and scaling makes none.

## What to know before you use it

- **Ask a gauge first.** Hold the months of AORC and of PRISM against those of a
  rain gauge near your basin, or take the mean flow of many years from both
  ([quick start, section 9](./quick_start.md#9-before-you-use-a-number)). To see
  whether PRISM itself uses that gauge, look into the file of a month in the
  cache: its list `*.stn.csv` has the stations of that month.
- **One gauge can make a month of PRISM.** In January 2017 PRISM has 232 mm on
  Camp Branch, a basin of 3.4 km2 in North Carolina, and AORC 99 mm. Four gauges
  15 to 39 km away had 78 to 157 mm. In that month PRISM had a gauge on a summit
  2 km from the basin. Nobody can say from these numbers what fell. In January
  and February 2016 it was the other way round: AORC has half of what the four
  gauges had in their mean, and PRISM is near them. So look at the factors in
  the report, and ask a gauge where one is far from 1.
- **PRISM has steps of its own.** Trinity, the only gauge in the Chiwawa basin,
  began to measure in August 2010, and PRISM uses it from September 2010 on.
  Before that its map has 0.6 times as much there as at the next gauge, and
  since 2011 about 0.8 times. With the water years 1992 to 2010, the flow leaves
  only 213 mm a year of PRISM, no more than of AORC. So do not compare the years
  before and after 2010 there. Besides, all maps of PRISM until December 2020
  follow its mean of 1981 to 2010, and those from January 2021 on that of 1991
  to 2020; the build says so where a period has both. PRISM itself
  [advises against](https://prism.oregonstate.edu/documents/PRISM_datasets.pdf)
  using its maps for trends over many years.
- **The storms grow with the month.** A factor of 2 doubles every hour of the
  month, its largest too. In the Chiwawa basin the largest hour of a cell goes
  from 49 to 60 mm with AORC and from 35 to 55 mm with NLDAS-2.
- **No hour of rain is made up.** If the source has a month without rain and
  PRISM has some, it stays dry, and no hour is multiplied by more than 10. The
  build says how many mm are missing by that: on the Chiwawa 9 mm in 14 years.
- **Too little snow stays too little.** A gauge catches only a part of the snow
  in wind, and PRISM does not correct that.
- **AORC and NLDAS-2 are no witnesses for PRISM, or against it.** Both are made
  with it: AORC until 2015 with its mean of 1981 to 2010, and NLDAS-2 with daily
  rain gauges that are spread by PRISM's mean. Since 2016 AORC and PRISM share
  the radar of the National Weather Service, from which PRISM takes a part of
  its pattern
  [east of the Rocky Mountains](https://prism.oregonstate.edu/documents/PRISM_datasets.pdf).
- **The newest months can still change.** PRISM makes the map of a month anew
  for six months. The build says so where that is the case. Now and then it
  corrects older ones too, such as
  [13 months of 2016 to 2019 in November 2025](https://prism.oregonstate.edu/notices/notice_20251107.php).
  The manifest has a checksum of the maps of each year.

PRISM's data are free. Whoever uses them is asked to name "PRISM Group, Oregon
State University, https://prism.oregonstate.edu" and the day of the download,
which the build and the report give.

How all of this was measured is in
[`audit/prism_2027_01_01.md`](./audit/prism_2027_01_01.md).
