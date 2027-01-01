# Scaling precipitation to PRISM monthly totals

Hydrologic models need hourly precipitation. By default, Forktail takes it from
AORC. Forktail can also scale this hourly precipitation so that its monthly
totals match PRISM, a gridded dataset that uses many more rain gauges and, east
of the Rocky Mountains, radar as well. This page explains the method, shows the
result for the Chiwawa River basin in Washington, and summarizes where scaling
brings precipitation closer to rain gauges and where it does not.

**Scaled precipitation has the monthly totals of PRISM. Whether those totals are
more accurate than AORC in your basin can only be judged from rain gauges or
measured streamflow.** The option is off by default and does not replace
calibration.

## Three datasets, four hourly series

| Dataset | Producer | Time step | Grid spacing | Available since |
|---|---|---|---|---|
| AORC v1.1 | NOAA | hourly | about 800 m | 1979 |
| NLDAS-2 | NASA | hourly | about 12 km | 1979 |
| PRISM | Oregon State University | monthly | about 800 m | 1895 |

Monthly PRISM data do not show when precipitation fell within a month, so a model
cannot run on PRISM alone. AORC and NLDAS-2 provide the hourly timing. Together
they give four hourly series that can drive a model: AORC, NLDAS-2, AORC scaled
to PRISM, and NLDAS-2 scaled to PRISM.

**Example.** For November 2021, mean precipitation over the Chiwawa basin is 367
mm in AORC and 426 mm in PRISM. The scaling factor for that month is 426 / 367 =
1.16. An hour with 5.0 mm becomes 5.8 mm, and a dry hour stays dry. NLDAS-2 has
275 mm in the same month, which gives a factor of 1.55. These are basin means.
Forktail computes a separate factor for each forcing grid cell and each month.

## How to enable scaling

```yaml
forcing:
  form: aorc
  monthly_precipitation: prism    # without this line: as_is
```

Scaling works with AORC and with your own gridded forcing (`form: grid`), such as
NLDAS-2 in a NetCDF file. It is not available for station records, because
Forktail does not alter gauge measurements. Only precipitation changes. DHSVM has
its own option named PRISM, which stays `FALSE` in `INPUT`: the precipitation is
already scaled when DHSVM reads it.

The first build downloads one map of the conterminous United States for each
month, 60 MB per month or 0.7 GB per year. The maps stay in `case.cache_dir`, and
other basins reuse them. PRISM sends the same file to one IP address at most twice
in 24 hours, so Forktail downloads each map only once. If PRISM refuses a
download, the build stops with a message and keeps the maps that it already has.
Run it again the next day to download the rest.

The build reports the change. For October and November 2012, it prints:

```text
forcing: the precipitation of AORC v1.1 is brought to the monthly sums of PRISM: 351.0 mm over the period become 520.5 in the mean of the basin (+48.3%), and the month that changes most is 2012-10, from 161.9 to 246.8 mm; 3 maps of PRISM, fetched on 2027-01-01 and kept in /home/you/chiwawa/cache
```

Two months need three maps because a PRISM month begins at 12:00 UTC on the last
day of the previous month. The check report lists the precipitation total and the
scaling factor for each month.

## The Chiwawa River basin

![Precipitation in the Chiwawa River basin, 2011 to 2024. (a) Annual
precipitation from AORC, NLDAS-2, and PRISM, and from AORC and NLDAS-2 scaled to
PRISM. (b) Mean monthly precipitation from the same sources. (c) Hourly
precipitation from AORC and NLDAS-2 during a storm in November 2021, original and
scaled. (d) Ratio of AORC, NLDAS-2, and PRISM to four rain gauges in and around
the basin.](./figures/precipitation.png)

| Hourly precipitation | Mean 2011–2024 (mm/yr) | Share of PRISM | P − Q, water years 2012–2024 (mm/yr) |
|---|---|---|---|
| AORC | 1,308 | 85% | 269 |
| NLDAS-2 | 1,094 | 71% | 59 |
| AORC scaled to PRISM | 1,531 | 100% | 503 |
| NLDAS-2 scaled to PRISM | 1,532 | 100% | 503 |

P − Q is precipitation minus measured runoff. Both scaled series match the PRISM
totals, but their storms differ, because each series keeps the hourly timing of
its source (panel c).

The last column is an independent test. It uses streamflow at the USGS gauge near
the basin outlet
([12456500](https://waterdata.usgs.gov/monitoring-location/USGS-12456500/)), and
none of the precipitation datasets uses streamflow. Over many years, P − Q
approximates evapotranspiration, provided that changes in storage, groundwater
exchange, and diversions are small. Mean runoff for water years 2012 to 2024 is
1,019 mm/yr, and USGS models give
[424 and 485 mm/yr](https://pubs.usgs.gov/sir/2007/5007/table2.html) of
evapotranspiration for two nearby basins. In this period, PRISM precipitation is
therefore the most consistent with measured streamflow, AORC is low, and NLDAS-2
is much too low. The four rain gauges in panel (d) support nearly the same
conclusion, but PRISM uses all four, so they do not test PRISM independently.

## Where it helps

This comparison uses 79 USGS rain gauges that PRISM does not use: none of its
stations lies within 2 km of them. At each gauge, monthly AORC precipitation for
the surrounding grid cell was compared with the measured total, before and after
scaling to PRISM. The first four rows give the number of gauges at which the
scaled totals are closer to the measurements. The last two rows give the mean
absolute error of the monthly totals as a percentage of measured precipitation
(median of all gauges).

| | 2011–2015 | 2016–2019 | 2020–2024 |
|---|---|---|---|
| South, mostly Georgia, the Carolinas, and Tennessee | 36 of 40 | 13 of 42 | 17 of 37 |
| North, from Minnesota to Massachusetts | 9 of 11 | 9 of 19 | 15 of 20 |
| West of 100° W, half of them in Colorado | 4 of 11 | 8 of 9 | 8 of 11 |
| All gauges | 49 of 62 | 30 of 70 | 40 of 68 |
| Median error, AORC | 15% | 10% | 11% |
| Median error, AORC scaled to PRISM | 11% | 11% | 10% |

Outside the South, the comparison covers only May to September, so it says nothing
about snow.

- **Through 2015,** the scaled totals are closer at about four out of five gauges,
  but not in the West.
- **Since 2016,** AORC precipitation has been based on hourly radar and gauge
  analyses. It is closer to the gauges than before in the South and the North, but
  not in the West. The scaled totals are closer at most gauges in the West and,
  since 2020, in the North.
- **In the South, the result depends on location.** Of the 42 gauges, 17 are
  within 60 km of Atlanta. There, AORC without scaling is closer at 16 of 17
  gauges in 2016–2019 and at 11 of 15 since 2020, so leave the option off. At the
  other southern gauges the two are about even: the scaled totals are closer at 12
  of 25 and at 13 of 22. Check a gauge near your basin.
- **Since 2016, the comparison may favor AORC.** PRISM does not use these gauges,
  but AORC may. It is based on National Weather Service analyses, and the Weather
  Service receives data from most of these gauges in real time.
- **No western gauge is in Washington or Oregon.** For that region, the only
  evidence here is the comparison with Chiwawa streamflow above.
- **Scaling reduces the 2016 discontinuity in AORC.** From 2011–2015 to 2016–2019,
  the ratio of AORC to gauge precipitation changes by 5.8%, and the ratio of the
  scaled totals by 2.7% (median of 50 gauges). Around 2020, AORC has no such
  discontinuity at these gauges, and scaling does not introduce one.

## What to know before you use it

- **Check a gauge first.** Compare monthly AORC and PRISM totals with a rain gauge
  near your basin, or compare P − Q for both datasets over many years
  ([quick start, section 9](./quick_start.md#9-before-you-use-a-number)). To see
  whether PRISM itself uses that gauge, open the cached file for a month. Its
  `*.stn.csv` lists the stations for that month.
- **A single gauge can dominate a PRISM monthly map.** In January 2017, PRISM has
  232 mm at Camp Branch, a 3.4 km² basin in North Carolina, and AORC has 99 mm.
  Four gauges 15 to 39 km away measured 78 to 157 mm. In that month, PRISM used a
  gauge on a summit 2 km from the basin. These numbers cannot show which value is
  right. January and February 2016 show the opposite: AORC has half the mean of
  the four gauges, and PRISM is close to it. Check the scaling factors in the
  report, and compare with a gauge wherever a factor is far from 1.
- **PRISM has discontinuities too.** Trinity, the only gauge in the Chiwawa basin,
  began measuring in August 2010, and PRISM has used it since September 2010.
  Before then, PRISM precipitation at Trinity was about 0.6 times that at Lyman
  Lake, 3.8 km outside the basin. Since 2011 it has been about 0.8 times. For
  water years 1992 to 2010, P − Q with PRISM is only 213 mm/yr, no more
  than with AORC. Do not compare the periods before and after 2010 there. In
  addition, all PRISM maps through December 2020 follow the 1981–2010 normal, and
  those since January 2021 follow the 1991–2020 normal. The build reports it when
  a simulation period includes both. PRISM itself
  [advises against](https://prism.oregonstate.edu/documents/PRISM_datasets.pdf)
  using its maps for long-term trends.
- **Scaling changes storm intensity.** A factor of 2 doubles precipitation in
  every hour of the month, including the largest. In the Chiwawa basin, the
  highest hourly value in any grid cell rises from 49 to 60 mm with AORC and from
  35 to 55 mm with NLDAS-2.
- **Dry hours stay dry.** If the source has no precipitation in a month but PRISM
  does, that month stays dry. No factor exceeds 10. The build reports how much
  precipitation is missing as a result: at Chiwawa, 9 mm in 14 years.
- **Snow undercatch remains.** In wind, a gauge catches only part of the snowfall,
  and PRISM does not correct for this.
- **AORC and NLDAS-2 are not independent of PRISM.** AORC through 2015 was derived
  with the 1981–2010 PRISM normal. NLDAS-2 uses daily rain gauges interpolated
  with a PRISM normal. Since 2016, AORC and PRISM have both used National Weather
  Service radar data, from which PRISM takes part of its spatial pattern
  [east of the Rocky Mountains](https://prism.oregonstate.edu/documents/PRISM_datasets.pdf).
- **Recent months can still change.** PRISM updates each monthly map for six
  months. The build reports it when your period includes such months. PRISM
  occasionally corrects older maps too, such as
  [13 months from 2016 to 2019 in November 2025](https://prism.oregonstate.edu/notices/notice_20251107.php).
  The case manifest has a checksum for the maps of each year.

PRISM data are free to use. Please cite them as "PRISM Group, Oregon State
University, https://prism.oregonstate.edu" with the download date, which the
build and the check report give.

[`audit/prism_2027_01_01.md`](./audit/prism_2027_01_01.md) documents the methods
and results.
