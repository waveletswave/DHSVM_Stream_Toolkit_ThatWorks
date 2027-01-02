# Plan for Forktail v0.1

A preprocessor for distributed hydrological models: from a basin boundary, a
grid and a period to a case the model runs, for more than one model. Release
target 2027-01-07. Tasks and acceptance: [TASKS.md](TASKS.md). Working rules:
[AGENTS.md](../../AGENTS.md).

This file and TASKS.md are the current plan. Change them by pull request when
a decision or a measurement changes them. Until January 1, 2027 the package had
the working name `casewright`. Versions checked on 2026-12-25:
Toolkit `d806329`, wader `8f14c04`, DHSVM-PNNL `e6f333d`, EF5
`chrimerss/EF5@ac5b513`, pyflwdir 0.5.12 and 0.6.0, GRASS 8.3.2.

## 1. Scope

| part | models | v0.1 |
|---|---|---|
| A, regular grids | DHSVM; EF5/CREST; then wflow_sbm and two or three of VIC, LISFLOOD, WRF-Hydro, mHM, PCR-GLOBWB | DHSVM complete, EF5/CREST; wflow_sbm only if time is left |
| B, unstructured meshes | chosen when A is done | no code; the standard case leaves room for it |

Part A is finished when a named list of models runs, because "works for every
grid model" cannot be tested. Out of scope: semi-distributed models, and
models that couple three-dimensional groundwater (ParFlow).

Not in v0.1: roads, impervious area, shading and stream temperature,
calibration, a graphical interface, automatic downloads outside the United
States (local files work everywhere).

Reading an input and running to the end shows that formats and links are
right. Simulation skill is not something v0.1 promises.

## 2. Design

```
data sources     DEM, soil, land cover, forcing (downloaded or local files)
    |
standard case    one model-neutral data set; every variable has units,
    |            coordinate system, source and license
adapters         dhsvm, ef5, later wflow_sbm and others
    |
checks           own tests for the generation steps; wader for the finished
                 case; a short run of the real model
```

A new model needs an adapter and its rules in the checker, and no change to
terrain, soil or forcing code. An adapter declares the variables it needs,
writes the files, names the wader rule set that applies, and comes with a
small case that runs.

### 2.1 The standard case

Contents: grid and mask; the original DEM and, separately, the DEM used for
routing; flow direction and drainage area; tables of reaches, channel cells
and outlets; a soil class for every cell, the table of the classes with the
source of each value, and soil depth; a vegetation class for every cell with
the day from which the map holds, and the table of the classes with the
source of each value; forcing; PET and how it was computed; and a
manifest with data versions, download dates, checksums, licenses, software
versions, the commit of this package, parameter values and the reason for each.
Rasters and forcing are NetCDF; the network is a vector file with tables.

Room to leave now, because it is costly to add later:

- **Spatial discretization** is a layer of its own. Other code does not assume
  a regular grid; part B attaches here.
- **Grid coordinates** may be projected or longitude/latitude. Cell areas are
  not assumed equal.
- **Flow direction** has one encoding inside (ESRI); adapters convert.
- **Channels** can be vector reaches (DHSVM) or raster routing (EF5).
- **Resolution** of land surface and routing may differ, with a stored
  mapping between the two.
- **Vegetation** has a time dimension, for fire and land-use change.

v0.1 implements what DHSVM and EF5 use. The rest is defined, and stops with a
clear error when asked for.

### 2.2 Flow-direction encodings

| encoding | E | NE | N | NW | W | SW | S | SE | evidence |
|---|---|---|---|---|---|---|---|---|---|
| GRASS | 8 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | `segments_from_raster.py` reads these |
| EF5, `ESRIDDM=false` | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | source: `Defines.h:30-38` |
| ESRI, pyflwdir D8, EF5 `ESRIDDM=true` | 1 | 128 | 64 | 32 | 16 | 8 | 4 | 2 | source: `BasicGrids.cpp:1385-1417` |
| PCRaster LDD (wflow) | 6 | 9 | 8 | 7 | 4 | 1 | 2 | 3 | reported: pyflwdir `core_ldd.py` |

Inside, the ESRI encoding is used because half of its values are above 8, so a
mix-up with a 1-to-8 encoding shows. In GRASS a negative code means that flow
leaves the region.

### 2.3 Terrain and network

1. **Route first, clip afterwards.** Directions are computed on the unclipped
   DEM, with terrain beyond the basin on every side.
2. **The polygon picks the outlet; the flow directions define the basin.** The
   outlet is the cell in the polygon whose upstream area overlaps the polygon
   best (intersection over union), and the basin is every cell upstream of it.
   An overlap below 90% stops the run. Clipping by the polygon itself cuts the
   main stem again if the polygon is off by one cell (section 3.2), and the
   largest drainage area in the polygon is often that of another river near
   the mouth (`docs/audit/routing_2026_12_26.md`).
3. **Outlet rule.** Every outlet is reported with its position and drainage
   area. The run stops if the largest outlet is not at the lowest place in the
   basin (on the DEM with depressions filled, so that a quarry or a lake bed
   does not count; cells tied for the lowest elevation all do), or if the other
   outlets together drain more than 1% of the basin, unless the configuration
   allows it. The 1% is a choice, not a measurement.
4. **Engine.** pyflwdir is the default: it installs with pip, so CI can test
   the whole chain. It fills the depressions; the directions are the steepest
   descent on the filled surface, because pyflwdir's own favor diagonals. GRASS is optional for users and is the tested reference:
   outlet acceptance (T08) and both flow benchmarks (T11, T18) run with both
   engines, and outlet position, reach count and flow difference are reported
   side by side.
5. **Channel slope** is drop over length, with a floor. Width and depth follow
   drainage area through hydraulic geometry: Bieger et al. (2015), by
   physiographic region, doi:10.1111/jawr.12282.
6. **Cut depth** is separate from channel depth. The default is 0.95 x soil
   depth, configurable, computed from the soil depth map DHSVM finally reads
   (section 2.7). See the caution in section 3.3.
7. Writers put a valid soil and vegetation class outside the basin too.
8. **A case for DHSVM is checked against DHSVM's own flow directions.** DHSVM
   reads none: it takes them from the DEM, whatever directions the network
   was made from (section 4). `forktail build` follows them on the DEM of
   the case, for eight routing neighbors, and stops where they lead from a
   cell of the basin to no channel cell, because the water of that cell would
   stay on the ground without a message. It names the number of cells, their
   share of the basin and the places with their coordinates.
   The DEM is not changed: DHSVM gets the original one, and the user repairs
   it, or allows such cells up to a share of the basin,
   `routing.max_stranded_share`, 0 by default. The manifest keeps the count,
   the share and every place, zeros too. The maintainer decided on 2026-12-27
   that the build checks and changes no DEM (issue #58). PNNL's Chiwawa DEM
   stops it with 234 cells for pyflwdir (0.43%) and 997 for GRASS (1.81%);
   Camp Branch passes (`docs/audit/stranded_water_2026_12_27.md`). Both basins
   that were tried for the quick start stop it as well, with 2.38 and 0.78% on
   a DEM of 1 arc-second, and Cane Creek with 1.40% on the map that the build
   downloads now (section 2.10).
   So the quick start has a repair that the user runs:
   `docs/examples/lower_dem.py` starts at the lowest cell of each place where
   water stays, follows the flow directions of the case to the first channel
   cell, and lowers each cell on the way that is not below the one before. On
   Cane Creek that is 15 of 21,679 cells, by 0.42 m at most. It was tried on 64
   basins in 16 regions, with cells of 30 m and of 10 m, and after it every one
   can be built with `pyflwdir`, and with cells of 30 m all but one with GRASS.
   That includes lakes, dunes and karst, where the water may well stay in the
   field, so the user looks at the places first, and `--leave` keeps one as it
   is. A finer DEM has more such places, and with fewer channels more water
   comes to them: the 2.38% of Cane Creek become 21% with cells of 10 m, and
   29% with channels that begin at 1 km2 in place of 0.1
   (`docs/audit/quick_start_2026_12_30.md`).
9. **Where channels begin** is the choice of the user, `routing.channel_area_m2`,
   0.05 km2 in the example. The package chooses nothing there. The check report
   says whether the area passes the constant drop test of Tarboton, Bras and
   Rodriguez-Iturbe (1991), doi:10.1002/hyp.3360050107, and suggests a least
   area by a rule of its own (issue #94, section 2.12). The test knows heights
   alone, and it is no judge of where streams are. In 14 of 62 basins of 25 to
   60 km2, and on Chiwawa, the area that the report suggests gives fewer km of
   channel than the USGS has mapped as streams. The smallest area that passes,
   which the papers take, does so in 6 of these 14, and on Chiwawa too. And the
   test has nothing against channels in dunes and on karst. So the report asks
   for a look at a map where an area fails. The default of 0.05 km2 fails in 45
   of the 62, and in 59 it gives more km of channel than are mapped. It stays
   because the maps leave out many small streams: field surveys in the southern
   Appalachians find about twice as many km, and channels that begin at less
   than 0.05 km2 (`docs/audit/constant_drop_2026_12_31.md`).

### 2.4 Checks

[wader](https://github.com/waveletswave/wader) is an independent checker for
finished cases: it generates nothing and depends on no generator. This package
therefore has no checker of its own, only tests of its generation steps
(units, missing data, conservation of totals, encodings). wader rules are
cited by full name, such as `DHSVM-NET-006`. Where a case keeps something on
purpose that a rule calls an error, as the comparison with PNNL's Chiwawa run
does, the error is listed beforehand with its reason, and there is no other
(decided by the maintainer on 2026-12-27; the list is in TASKS.md, T18). The
report of a case holds what wader found against such a list (section 2.12).

### 2.5 Forcing: point stations and grids

The maintainer asked on 2026-12-26 that both forms are supported, and
confirmed the design with issue #55. Records:
`docs/audit/forcing_2026_12_27.md` and, for AORC,
`docs/audit/aorc_2026_12_27.md`. NLDAS-2 came on the maintainer's wish of
2027-01-01 (issue #105, `docs/audit/nldas2_2027_01_01.md`).

**Where the weather comes from**, `forcing.form` in the configuration:

| `form` | the series come from |
|---|---|
| `stations` | a text table for each station, with its position and elevation; one list says what the columns hold, each with its unit |
| `grid` | a NetCDF file with the variables as (time, y, x) on a regular grid of its own, and the elevation of its cells |
| `aorc` | AORC, NOAA's hourly weather on a grid of 30 arc seconds, fetched for the basin. It needs no file |
| `nldas2` | NLDAS-2, the hourly weather of NASA and NOAA on a grid of 1/8 degree, fetched for the basin. It needs no file, but a token of NASA that the user makes |

There are six variables: air temperature, wind speed, relative humidity,
shortwave and longwave radiation from the sky, and precipitation. The
standard case holds them for every interval of the period, in UTC, by station
or by grid cell, each with its elevation. It keeps the time step of the
source; an adapter makes the means and sums that its model needs. The
elevation is the one that the user gives, for the lapse rates start there.
Where the DEM differs from it by more than 100 m the build says so.

**The clock.** `utc_offset_hours` is the clock of the time stamps, and
`stamp` says whether a stamp marks the start or the end of its interval.
Neither has a default, and the build tests them with the sun: no record can
hold more shortwave than reaches the top of the atmosphere in its interval.
A clear day that is read an hour late or early breaks this at sunrise or at
sunset. The build prints the share of the records with shortwave that do, and
the solar hour at which the mean day is warmest, and keeps both in the
manifest. Above 2% it stops, unless `on_clock_problem` is `report`. A made
year of clear days has no such record when it is read rightly, 9% when it is
read one hour off, and 63% when its clock, Eastern Standard Time, is declared
as UTC (`tests/test_forcing.py`).

PNNL's Chiwawa example shows what this finds, and where the limit is strict.
A stamp of its tables marks the end of three hours, Pacific Standard Time.
DHSVM takes it for the start. Read so, half of the records with shortwave lie
above the top of the atmosphere and the mean day is warmest at 19:30. Read as
the end, 7 to 13% do and it is warmest at 16:30. These are left because the
tables, which were made from daily values, follow a sun of their own, about
17 minutes late. The build stops for them as well, and says that no other
clock helps.

**Values.** A model reads -999 as a number. So a record that is missing or
outside the range of its variable stops the build, with a count and the first
of them. Gaps of up to `fill_gaps_up_to` records are filled on request, by a
straight line in time. For the shortwave it is the share of the radiation at
the top of the atmosphere that goes in a straight line, so a night in a gap
stays dark and a day gets its noon. Cut out of a year of good hours and
filled, a gap of one hour is 8 to 10 W/m2 off (root mean square) and one of 25
hours 64 to 69; with a straight line of the shortwave itself it was 18 to 21
and 332 to 339. What a sensor reads just outside the range, such as a little
below 0 at night, is set to the limit. Both are counted and printed.

**Means.** A wrong unit can leave every number inside its range where 0 is in
it: a relative humidity as a share that is declared as percent, W m-2 that are
declared as J m-2, a shortwave that is always 0. So every build prints the
mean of each variable over the period, of the shortwave also its share of what
reaches the top of the atmosphere, and of the precipitation the amount and its
rate in a year. Outside of wide limits, which are a choice (`LIKELY` in
`forcing.py`), a note says that the mean is unlikely; nothing stops. Both are
kept in the manifest.

**The cells of a grid.** The case takes those that are the nearest one to at
least one cell of the basin. So a basin that no cell center lies in gets the
cells around it. A cell of the basin where the grid has no data stops the
build, unless `missing_in_basin` is `nearest`.

**AORC**, the Analysis of Record for Calibration, version 1.1 (Fall et al.
2023, doi:10.1111/1752-1688.13143), has every hour from February 1979 on for
the conterminous United States, in cells of 30 arc seconds, about 800 m. Every
number of the two test cases was made a second time by other code, from the
bucket on.

- *What is fetched* (`forktail.aorc`). NOAA keeps a Zarr store for each year
  in a public bucket, cut into pieces of 144 hours by 128 rows by 256 columns.
  The pieces under the basin are fetched whole, eight variables with about 1 GB
  for a year, and checked against the checksums of the bucket; the cells around
  the basin are kept, 22 MB of a year for Camp Branch and 151 MB for Chiwawa. A
  basin on an edge of the pieces needs two or four times as many. Before a
  number is read, the layout of the store is compared with the one that is
  known here.
- *What an hour holds.* A stamp of AORC is the end of an hour of rain. For all
  else it is a moment: its documentation says so for the temperature, and the
  sun shows it for the shortwave. So an hour of the case has the rain of the
  stamp at its end, and the mean of its two ends for the others. A period that
  ends with a year needs the first record of the next one.
- *The shortwave* between two moments follows the sun and not a straight line.
  The mean of the two ends is multiplied by what the sun makes of such a mean
  at the top of the atmosphere, and an hour with the sun up at neither end is
  dark. Without it 6.6% of the hours with shortwave on Camp Branch lie above
  the top of the atmosphere, and with it none.
- *Relative humidity* is made from specific humidity, pressure and temperature,
  over liquid water at all temperatures, as WMO defines it. The three can lie
  above saturation together, in 4.8% of the hours on Camp Branch and 0.4% on
  Chiwawa; that counts as 100%. DHSVM takes the number for one over ice in
  frost (sections 4 and 7).
- *The elevation.* AORC names none. A cell has the mean of the DEM over it,
  which is what the documentation describes, and what the pressure of AORC
  shows for the years until 2015. From 2016 on temperature, humidity and pressure
  come from a grid of 2.5 km, whose terrain is smoother.
  The build compares the height that the mean pressure of each cell belongs to
  with its elevation, and says how far they are apart where that is more than
  100 m (standard deviation): 167 m on Camp Branch and 228 m on Chiwawa in
  2017. There the temperature is too low in valleys and too high on ridges. The
  numbers are not changed for it; section 7 says what it is worth in DHSVM.
  A cell reaches up to 1 km beyond the basin, so the DEM is checked there too:
  numbers that cannot be meters stop the build, and places at exactly 0 m in a
  cell that otherwise lies above 100 m do not count and are told. Both are
  values for missing data that a file does not declare, and they moved a cell
  by hundreds of meters.
- *The wind* of AORC is that at 10 m above the ground. DHSVM takes the wind of
  a station as that at `Reference Height` (section 4), 36 m in the example. The
  build tells of it where the two differ, and converts nothing; section 7 says
  what it is worth.
- *Hours without data and hours from a coarser grid.* AORC has no value of any
  variable on June 18, 2024. A period over it stops, unless `fill_gaps_up_to`
  is 25. Single variables are missing in single pieces of the store. That of
  Chiwawa, searched from October 1990 to September 2013, has no longwave
  radiation from July 25 to 28, 1996, on February 12, 1998, and from September
  13 to 15, 2006, and no northward wind from December 9 to 12, 1998. The
  longest of these need 97. The eight pieces around it have all of them. NOAA
  announced in April 2026 that values had been masked by mistake and that the
  stores are written again; these files are still those of December 2023. In
  374 hours from 2016 to 2022, 315 of them in 2018, the first week of January
  among them, the pressure is that of a grid of 12 km.
- *Too little precipitation on Chiwawa.* In the water years 1992 to 2013 AORC
  has 1,288 mm a year there, and 1,076 mm left the basin at the gauge. That
  leaves 212 mm to evaporate, where models of two basins nearby have 424 and
  485 mm (*reported*). Until 2015 AORC is made with PRISM's mean of 1981 to
  2010 (Fall et al. 2023, sections 2.2 and 2.4, *reported*), and that is the
  lowest of three: 1,305 mm there, where the means of 1971 to 2000 and of 1991
  to 2020 have 1,603 and 1,398 mm. The one station in the basin speaks for the
  highest. So AORC lacks 110 mm a year by the newest of the three and 315 mm by
  the oldest, in the valley behind the crest of the Cascades. These are the
  differences to two maps, and no bounds. The build cannot see that. A user
  can: where there is a gauge, the precipitation less the flow of many years is
  what is left to evaporate, and the EPA has PRISM's newest mean for every
  reach of a river (StreamCat) (`docs/audit/chiwawa_gauge_2026_12_30.md`).
- *Its precipitation is not made in the same way in all years.* From 2016 on it
  is no longer held to a climate (Fall et al. 2023, section 2.4.1, *reported*).
  In the two mountain basins that were looked at it changed: in the cell of the
  snow station Trinity on Chiwawa AORC has 60% of what the station measured in
  2011 to 2015, 75% in 2016 to 2019 and 102% in 2020 to 2024, and at Camp
  Branch 98% of NOAA's nClimGrid in 1980 to 2015 and 79% in 2016 to 2022
  (calendar years, by hand, `docs/audit/chiwawa_gauge_2026_12_30.md`). So years
  before and after 2016 are not to be compared with AORC alone where a fifth of
  the precipitation matters, for instance before and after the fire of that
  year.

**The monthly totals of PRISM**, on request (`forcing.monthly_precipitation:
prism`, `forktail.prism`, T30, `docs/audit/prism_2027_01_01.md`). The
maintainer asked for it on 2027-01-01: PRISM changes the precipitation and
nothing else. `docs/precipitation.md` explains it to users. All hours of a
month in a cell of AORC or of a grid are multiplied by one factor, so that they
add up to the month of PRISM.

- *It is off by default*, and then every file is the same byte for byte. PRISM
  is not always nearer to a gauge. Beside 79 gauges of the USGS that it does not
  use, the scaled months of AORC are closer at 79% of them in 2011 to 2015, 43%
  in 2016 to 2019 and 59% in 2020 to 2024, and in the South at less than half
  from 2016 on (run). Without the 17 gauges around Atlanta it is 74%, 55% and
  68%. It gives the totals of PRISM and is no calibration.
- *Months, not days.* PRISM has days too. But a year of them is 365 maps of 60
  MB, its day ends with the morning hour at which observers read, which the
  source does not know, and the more a time is cut up, the more often one of
  the two is dry and the other not. One factor for a month leaves the days of
  AORC as good as they were: beside the same gauges they have a correlation of
  0.96 to 0.97 with and without it (by hand).
- *The months are PRISM's own*, from 12 UTC on the last day of the month before
  to 12 UTC on their own last day. Over 14 years the factors scatter less with
  these than with months from midnight UTC or local midnight, on both basins and
  with both sources (run). The hours before and after the period that belong to
  the same month are read too, so an hour has the same number whatever period a
  case has.
- *The aim* is the mean of PRISM over those cells of the basin that take their
  weather from a cell of the source. So the basin has the total of PRISM with
  cells of 800 m as with cells of 12 km. The maps of 800 m are taken and not
  those of 4 km. In 2021 these are more than 10% off the finer ones at 5% of all
  places of 2.5 km2 west of 105 degrees west, and at 9% of those with more than
  1,000 mm (by hand).
- *What a factor cannot do.* A month without rain in the source stays dry. No
  hour is multiplied by more than 10, the limit that Hempel et al. (2013),
  doi:10.5194/esd-4-219-2013, section 3.1.2, set to a factor for a month. In 14
  years that costs 9 mm of 21,448 on Chiwawa and nothing on Camp Branch (run).
  The build tells how much is missing.
- *Missing hours.* Up to 24 hours that the source lacks in a month count as
  dry, and the build tells of them. With more the build stops, because the month
  could not be compared. If the period has no more than 24 hours of such a
  month, they stay as they are.
- *Not for stations.* What a gauge has measured is not changed, and PRISM is
  made from gauges.
- *PRISM has steps too*, where a gauge begins or ends. On Chiwawa its months fit
  the measured flow from 2010 on, when the snow station Trinity had begun, and
  before that they are as low as those of AORC (section 7).
**NLDAS-2**, the forcing of the second phase of the North American Land Data
Assimilation System (Xia et al. 2012, doi:10.1029/2011JD016048), has every hour
from January 1979 on between 25 and 53 degrees north and 67 and 125 degrees
west, in cells of 1/8 degree, about 12 km. A small basin lies in one of them.
It is fetched as AORC is, and from there on it is a grid. The measurements are
in `docs/audit/nldas2_2027_01_01.md`.

- *What is fetched* (`forktail.nldas2`). The primary forcing, File A, in version
  2.0 (NLDAS_FORA0125_H, doi:10.5067/THUF4J1RLSYG). NASA keeps a file for each
  hour, with the whole continent in it. So the cells come from its service for
  time series, which sends one variable of one cell for up to ten years in one
  answer, not 2 MB for a cell and a year. An answer is kept only if it names the
  product, the variable, the unit and the cell that were asked for and has every
  hour. The service wants to know who asks (section 2.10).
- *What an hour holds.* The rain of a record is the sum of the hour that ends at
  its stamp, and everything else is for the moment of the stamp (NASA's README of
  NLDAS-2.0, tables 3 and 8, *reported*). All but the rain comes from NARR, a
  reanalysis with a value for every three hours, and the way to the hours
  between shows in the numbers. Temperature, humidity, pressure and wind go in a
  straight line. The shortwave follows the sun. The longwave stands still for
  three records, 00, 01 and 02 UTC, then 03, 04 and 05, and is the mean of the
  three hours that begin at the first of them, as it is in NARR. So an hour of
  the case has the longwave of the record at its start. The rest is made as with
  AORC.
- *The elevation.* NASA brought temperature, pressure, humidity and longwave from
  the terrain of NARR to that of NLDAS-2, by 6.5 K/km and with the relative
  humidity as it was, and it gives the map of that terrain. The case keeps the
  numbers as they are and has the heights of this map, and not the mean of the
  DEM as with AORC. DHSVM and the adapter of EF5 bring the temperature from there
  to each cell of the basin by their `temperature_lapse_rate`. A basin can lie
  hundreds of meters off the mean of 12 km, and with another height for the cell
  it would be too warm or too cold by 0.65 K for each 100 m. The build says how
  far the two are apart where that is more than 100 m. Beside 54 public stations
  around the three basins, water years 2011 to 2015, it helps to go from the cell
  to the station by 6.5 K/km: the root mean square of the differences falls from
  1.22 to 1.02 K around Camp Branch, from 1.03 to 0.96 around Cane Creek and from
  2.15 to 1.66 around Chiwawa. There the stations show 3.6 K/km and not 6.5, as
  others found in the Cascades (3.9 to 5.2, Minder et al. 2010,
  doi:10.1029/2009JD013493, from the abstract). In both mountain basins the daily
  lowest is 1.9 K too high, and the daily highest 1.7 and 0.5 K too low: no lapse
  rate mends that.
- *No height, no data.* 608 cells along the coasts and the borders have numbers
  and no height in NASA's map, and count as cells without data; 45 on capes and
  islands have a height and no numbers.
- *The rain* has the sums of the days of NOAA's gauges, with an adjustment for
  the terrain after the climate of PRISM. Radar, satellites, hourly gauges or NARR
  only share a day out among its hours (NASA's page on the forcing, *reported*).
  Two things in this changed within the record, and the build tells a period that
  goes over such a day: in July 1996 what shares out the days (Ferguson and Mocko
  2017, doi:10.1175/JHM-D-16-0251.1), and in January 2012 the analysis of the
  gauges, which NASA says differs in the mountains of the West, along the coasts
  and at the border with Mexico.
- *Four days late in 2007.* From November 2 to December 31, 2007 the rain of the
  whole country lies on the wrong days. Fall et al. (2023) name the two months;
  beside 48 stations these are the only ones of the 564 from 1979 to 2025 in which
  the rain fits better on other days. The storm of December 2 and 3 in western
  Washington is not in it on any day. The build tells a period with these weeks,
  and the numbers stay as NASA has them.
- *Too little in the lee of a range.* On the Chiwawa it has 1,059 mm a year in the
  water years 1992 to 2013, where AORC has 1,288. The river alone carried 1,076 mm
  away, and in 13 of the 22 years more than fell in NLDAS-2.
- *Warmer while it snows.* On the Chiwawa NLDAS-2 is 1.6 K warmer than AORC in the
  hours with rain or snow from November 2009 to March 2010, and DHSVM has at most 205
  mm of snow and not 376. On the wet days of winter the stations around it show a
  fall of 2.8 K/km at the most, so 6.5 K/km makes the valleys too warm. At the one
  station in the basin NLDAS-2 is too warm on such days, and AORC too cold. In four of
  six other ranges of the West 6.5 K/km is right on such days.
- *It is no second opinion on AORC.* AORC takes its temperature, humidity and
  pressure from NLDAS-2 until 2015, the wind until 2017, and the radiation in
  all years (Fall et al. 2023, section 2.3, *reported*). The sums of the
  months of its rain come from another map, and until 2001 NLDAS-2 spreads
  them over the days (section 2.4.1, *reported*). In the water years 2010 and
  2015 the daily means of wind, humidity and shortwave of the two are the same
  on Chiwawa and Camp Branch, with a correlation of 1.000. What differs is the
  rain, and the terrain that the temperature is for. In the water year 2020
  only the radiation is the same. On Cane Creek AORC then has 1.9 m/s of wind
  and NLDAS-2 3.9, and at four airports nearby the measured wind lies between
  the two.

**For DHSVM** both forms become stations, one entry and one file for each,
with `Outside = TRUE`. In that mode the elevation is the one in the input
file (`InitMetSources.c:185`). DHSVM has a mode of its own for gridded
forcing (`Gridded Met data = TRUE`), which is not used:

- It takes only cells whose center lies inside the basin mask and stops when
  there is none, which a small basin with a coarse product would meet
  (`InitMetSources.c:338-348`, `381-382`).
- Its `Outside` option, meant to include the cells around the basin, asks for
  `lon >= LonWest && lon <= LonWest`, and opens a file name that was never set
  (`InitMetSources.c:361-362`).
- It gives each cell the DEM elevation at its center instead of the elevation
  the product was made for, so temperature is lapsed from the wrong height
  (`InitInterpolationWeights.c:36-38`).
- It takes the files in the order in which the folder lists them
  (`InitMetSources.c:320-325`), which differs from one disk to another. The
  order changes the last digits of the result (run).

`Interpolation` follows the case: `INVDIST` between stations, the default for
them, and `NEAREST`, the default for a grid. With `INVDIST` the nearest cell
of a fine grid has about a third of the weight, with `NEAREST` all of it.

A station for every cell has a limit. DHSVM keeps every station file open
(`InitMetSources.c:192`), so with the usual 1,024 open files 1,000 stations
run and 1,100 stop with "Cannot open file" (run). It costs time as well: five
days of Chiwawa take 3 s with 13 stations, 5 s with 100 and 32 s with 1,000
(reported: review of #41 to #48). The build counts the cells before it reads
a series and stops above 1,000. Chiwawa, 446 km2, needs 865 cells of AORC, so
a basin a sixth larger does not fit. Joining cells is left for then.

A station may lie outside the grid of the model, but not in the row of cells
just south of it. DHSVM takes it for one in the grid there, reads its maps
past their end and stops with a segmentation fault (run). It misreads the
column just east of the grid in the same way, and goes on. A station in
either is written one cell further out, and
`forktail.dhsvm.forcing.notes` says which. On PNNL's grid of Chiwawa two of
the cells of AORC are.

EF5 reads grids, so stations are interpolated for it, with the same weights
as DHSVM uses (section 2.11).

**Measured** on Chiwawa and Camp Branch, each with the rest of its present
input:

- With the tables that each case has now, read as DHSVM reads them, the
  package gives DHSVM the same stations and the same numbers, and DHSVM writes
  the same output files, byte for byte.
- The same series given as a grid and as stations gives the same output, byte
  for byte: the 13 tables of Chiwawa from a grid in degrees, and one series
  on grids of 28 cells of 1/16 degree and of 867 and 10 cells that lie as
  those of AORC.
- The mean precipitation of the basin in DHSVM differs by 0.01% from that of
  the source, and an hour of rain falls in the step that holds it, whether
  the clock of the model is UTC or not.
- PNNL's Chiwawa example reads its forcing three hours late. A stamp of its
  tables marks the end of three hours and DHSVM takes it as the start; the
  clock check found it, and the hour at which the daily amounts change says
  the same. Read as the end, the flow of the year at the outlet is 5% higher
  and the highest 1% of the steps carry 7% more; daily flow has a
  Nash-Sutcliffe efficiency of 0.87 against the present run, and 0.16 to 0.66
  at the points inside the basin.
- `NEAREST` in place of `INVDIST` for the 13 cells of Chiwawa takes 1% from
  the flow of the year at the outlet and adds 3% from November to March.

### 2.6 Soil

The maintainer chose SOLUS100 as the soil source of v0.1 on 2026-12-26 and
confirmed the design with issue #52. Records:
`docs/audit/soil_2026_12_27.md` and, for SOLUS100,
`docs/audit/solus100_2026_12_27.md`.

**The class of a cell**, `soil.map` in the configuration:

| `map` | the class comes from |
|---|---|
| `uniform` | one class for the whole grid |
| `file` | a local raster of class numbers on any grid, with a list that says which number is which class; a cell takes the class at its center |
| `solus100` | sand, silt and clay of SOLUS100, as the mean from 0 to 100 cm and over the area of the cell, through the USDA texture classes; downloaded for the grid (2.10) |

A cell has one class for all of its layers, as DHSVM reads one class map
(source: `InitTerrainMaps.c:224`, `234`). A class for each layer is refused.
Every cell of the grid gets a class (section 4): a cell that the source
leaves empty takes the class of the nearest cell that has one, outside the
basin always, inside it only when the configuration asks for that. The
manifest counts both. The place of a cell on another map is computed for
every cell, here and in 2.3, 2.7 and 2.8. What GDAL does by default, to save
time, lets it be an eighth of a cell of that map off, and gave 0.7% of the
cells of Chiwawa the land cover next door. rasterio's `reproject` can be told
otherwise only from version 1.5 on, and older ones say nothing, so
`forktail.grid.warped` does it for all (run:
`docs/audit/nlcd_2026_12_27.md`).

**SOLUS100** is the 100 m soil map of USDA-NRCS for the conterminous United
States, in the public domain (Nauman et al. 2024, doi:10.1002/saj2.20769;
version v100.2024.1, reported: the metadata of the product). It gives sand,
silt and clay in whole percent at 0, 5, 15, 30, 60, 100 and 150 cm.

- In 15.0 million cells spread over the country the three have a value at the
  same places and add up to 100 there (run). There is none on open water and
  none below bedrock (reported).
- The mean from 0 to 100 cm takes the values to change in a straight line
  from one depth to the next. A depth without a value takes that of the
  depth above, so a thin soil counts with what the map knows of it. The mean
  goes to the grid as the mean over the area of a cell, and the class is that
  of the mean.
- The standard case keeps the sand, silt and clay of every cell, and the
  manifest the version, the 18 files with their checksums, the day they were
  read and how many cells of the map had no value at each depth.

**The values of a class.** Fifteen, each with its source in the manifest. The
first of these that has a value gives it:

1. the configuration: `soil.classes` for one class, `soil.every_class` for
   all;
2. for the twelve USDA texture classes, the seven values that follow from
   texture. Porosity, pore size distribution (1/b), bubbling pressure and
   vertical conductivity are the class values of Cosby et al. (1984),
   doi:10.1029/WR020i006p00682, as WRF distributes them (`run/SOILPARM.TBL`
   at `e209f84`, v4.8.1; reported: not compared with the paper). Field
   capacity and wilting point are computed from the same retention curve at
   33 and 1500 kPa, bulk density from porosity with 2650 kg/m3 for the
   grains;
3. for the eight values that no texture table gives (lateral conductivity
   and its decrease with depth, depth threshold, maximum infiltration,
   capillary drive, albedo, thermal conductivity and capacity), PNNL's
   Chiwawa example, the same for every class.

Neither 2 nor 3 is calibrated, and `forktail build` names each class that
relies on them. A class with a name of one's own needs the seven values of 2
from the configuration.

**Layers.** `soil.layers_m` gives the thickness of the layers once for the
case. In DHSVM the layers of a cell are the root zones of its vegetation
class (section 4), so these thicknesses are written as the root zones of
every vegetation class (2.8).

**Measured** on Chiwawa and Camp Branch, each with the rest of its present
input:

- With the values of the present input files in the configuration, the
  package writes the same numbers and the same map, and DHSVM writes the same
  output files, byte for byte.
- SOLUS100 gives sandy loam to 99.7% of the basin of Chiwawa, loam to the
  rest, and sandy loam to all of Camp Branch. A second build that finds no
  network writes the same case and the same input for DHSVM.
- 161 basin cells of Chiwawa, 0.3%, have no value in SOLUS100, so that basin
  needs `missing_in_basin: nearest`. At 100 cm a third of the map's cells in
  the basin have none: the product leaves out what lies below bedrock.
- The defaults change the flow. With the classes of SOLUS100 and the table's
  values, flow from November to March is 21 to 30% lower on Chiwawa, the year
  within 1%. On Camp Branch it is 11% higher, and the highest 1% of the hours
  carry 20% more. One class of sandy loam everywhere gives the same numbers.
  With the default decrease of lateral conductivity as well (2.0 for Camp
  Branch's 3.5), daily flow has a Nash-Sutcliffe efficiency of 0.63 against
  the present run.
- These numbers compare runs that start each from its own state. When both
  start from the state file of the case, the Chiwawa outlet shows -46% from
  November to March where the soil accounts for -26%.

### 2.7 Soil depth and cut depth

Issue #53. Record: `docs/audit/soil_depth_2026_12_27.md`.

**The depth of a cell**, `soil.depth.map` in the configuration:

| `map` | the depth comes from |
|---|---|
| `formula` | the slope, the drainage area and the elevation of the cell, by the formula of PNNL's `soildepthscript.py` |
| `file` | a local raster of depths in m on any grid; a cell takes the value at its center |
| `uniform` | one depth for the whole grid |

The formula:

    depth = least + (greatest - least)
            x [ w_slope x (1 - (slope / max_slope)^p_slope)
              + w_area  x (area / max_area)^p_area
              + w_elev  x (1 - (elevation / max_elev)^p_elev) ]

Slope, area and elevation count up to their maxima and no further, and the
weights add up to 1. It is a rule of thumb: the script names no measurement
behind the formula or its numbers. Those numbers are the defaults here
(weights 0.7, 0 and 0.3; maxima 30 degrees and 1500 m; powers 0.25, 1 and
0.75; source: `soildepthscript.py:41-52`, `67-78`). The least and the
greatest depth have no default, there or here (source:
`createstreamnetwork.py:43-44`): they are the choice that decides the map,
and a range that suits one basin does not suit another (see below, the soil
survey). Among the cells at or above a maximum the term makes no difference;
`forktail build` prints their share of the basin for each term, and the
manifest holds it.

What differs from PNNL's script:

- **Slope** is Horn's (1981, doi:10.1109/PROC.1981.11918) on the DEM of the
  case, which reaches at least one cell beyond the basin on every side
  (section 2.3). The script calls the Slope tool of ArcGIS, whose help gives
  the same differences (reported). A neighbor without elevation, which a
  basin cell has only where the DEM itself ends or has a hole, counts as
  high as the cell, as that help says the tool does; the cells it was used
  for are counted and named in the output.
- **Drainage area** is in km2. The script takes a count of cells with a
  largest count of 100,000, which is another area on every grid, so the
  largest area has no default and must be given once the term has a weight.
  PNNL's weight for it is 0.
- An elevation below 0 counts as 0. Weights that do not add up to 1 are
  refused; the script prints a line and writes no map.

Every cell of the grid gets a depth (section 4): a cell that the source
leaves empty takes the depth of the nearest cell that has one, as for the
soil classes. The standard case refuses a depth that is no number, a depth
of 0 or less or above 100 m, and a basin cell whose soil is not deeper than
the soil layers add up to; the message gives the number of such cells and
the shallowest. Bedrock data make no map here: the soil survey is a
comparison only.

**Cut depth.** `forktail build` gives every channel cell its cut depth
from the soil depth of that cell: `channels.cut_depth: soil_depth` (the
default) for `channels.cut_depth_fraction` of it, 0.95 by default, or
`bank_height` for the bank height of the reach where that is less.

**Measured** on Chiwawa and Camp Branch, every map of the formula with the 2
and 6 m of the earlier pipeline:

- In every cell inside the basin the map is that of the earlier pipeline,
  within 5e-07 m on its own DEM. At the edge of the basin that pipeline had
  no slope and took the mean slope of the neighbors, which is 6 to 7
  degrees too steep there; with the terrain beyond the basin the soil at the
  edge is 0.15 to 0.23 m deeper on average. On Chiwawa that moves no flow
  number by more than 0.3%. On Camp Branch, where the DEM is also another
  cut, flow volumes move by 0.1% and the low flow by 0.5%.
- Where a neighbor has no elevation, counting it as high as the cell had
  the smallest error of four rules: 0.20 and 0.17 m (RMS) in depth on the
  two basins, against 0.29 and 0.34 m for the mean slope of the neighbors.
- The range decides the flow between storms. On Chiwawa 2 to 6 m, in place
  of PNNL's map of 0.97 to 1.52 m, lower the volume of the year at the
  outlet by 0.9%, double its flow from November to March and take 23% from
  its highest steps, each run from its own state.
- Cut depths belong to the map. With cut depths made from the new map,
  Chiwawa gives 13% more from November to March than with PNNL's cut depths
  left under it.
- PNNL's own Chiwawa map holds four depths and is not the formula's. A case
  keeps such a map with `map: file`: every basin cell keeps its number, and
  DHSVM writes the same output files, byte for byte.
- Beside the soil survey (SSURGO, largest component of each map unit): on
  Chiwawa bedrock is listed under 47% of the basin, at 0.99 m in the median,
  and 2 to 6 m lie below it in 99% of those cells. On Camp Branch 70% of the
  basin has no restrictive layer within the 2.03 m that the survey
  describes; under the other 30% it lists bedrock at 0.38 m in the median.

### 2.8 Vegetation

The maintainer chose Annual NLCD and a table of values for each class on
2026-12-26, and confirmed the design with issue #54. Records:
`docs/audit/vegetation_2026_12_27.md` for the user's own classes and the burn
classes, `docs/audit/nlcd_2026_12_27.md` for Annual NLCD, and
`docs/audit/leaf_area_2026_12_29.md` for the leaves of its forests, which
changed after that and has the flows with the table as it is now.

**The class of a cell**, `vegetation.map` in the configuration:

| `map` | the class comes from |
|---|---|
| `uniform` | one class for the whole grid |
| `file` | a local raster of class numbers on any grid, with a list that says which number is which class; a cell takes the class at its center |
| `nlcd` | Annual NLCD of the `year` that the configuration names, fetched for the grid (2.10); a cell takes the class at its center |

Every cell of the grid gets a class, filled and counted as for the soil. The
map holds from `vegetation.date` on, the day the period starts unless
another is given; one of Annual NLCD from the first day of its year on, and
its year has no default. In the standard case it has a time axis, with this
one day on it so far: DHSVM reads one map for a run (source:
`InitTerrainMaps.c:569-595`), and a second one belongs to the land-use change
over time that is left for v0.2 (section 4). A map of a later day than the
start of the period is used, and told. A class raster may cover a whole
country; only the part under the grid is read.

**The values of a class.** `canopy` says which layers it has: an overstory,
an understory, both, or none. An overstory has nineteen values and an
understory nine, each with its source in the manifest. The first of these
that has the value gives it:

1. the configuration: `vegetation.classes` for one class,
   `vegetation.every_class` for all;
2. for the classes of Annual NLCD, the table below;
3. for the values that say how a canopy passes light, wind and snow and how
   its stomata close, twelve of an overstory and four of an understory,
   PNNL's Chiwawa example, the same for every class.

What comes from 2 or 3 is not calibrated, and `forktail build` names each
class that relies on it. The other values say which vegetation it is and have
no default with `uniform` and `file`: cover, height, trunk space, leaf area
and albedo of each month, the least resistance of the stomata, and the share
of the roots in each soil layer. Those shares have to add up to 1, which
DHSVM does not check.

**The table for the classes of Annual NLCD** (`forktail.nlcd`). DHSVM comes
with none: PNNL's input files have one class each. The four forest classes,
woody wetlands among them, have an overstory and an understory; shrub, grass,
pasture, crops, herbaceous wetlands and the two lower classes of developed
land an understory; the other five no canopy.

| values | from |
|---|---|
| cover of a forest, height, trunk space, albedo, least resistance | the rows for NLCD in the table of the Noah land surface model, as WRF distributes it (`run/VEGPARM.TBL` at `e209f84`) |
| least resistance of grassland, pasture and herbaceous wetland, 125 s/m, and of crops, 85 s/m | the mean of the largest conductance that was measured on leaves, 8 mm/s in temperate grassland and 12 mm/s in crops (Kelliher et al. 1995, Table 1 and page 8). Noah's table has 40 s/m for all four. The maintainer chose this on 2026-12-27 and left the forests with Noah's numbers |
| leaf area of each month | the table of Noah-MP in WRF (`run/MPTABLE.TBL` at v4.3), by way of its own classes |
| season of the leaves in deciduous forest, mixed forest and woody wetland | measured in deciduous forest at 14 sites of the National Ecological Observatory Network (Brown et al. 2025), with the largest month of Noah-MP. Mixed forest is the mean of evergreen and deciduous forest, as it is there. The maintainer chose this on 2026-12-29 (issue #80, `docs/audit/leaf_area_2026_12_29.md`) |
| roots | Jackson et al. (1996), Table 1, scaled to the depth of the soil layers |
| understory of a forest | PNNL's Chiwawa example, the same under every forest; the two tables of WRF have one canopy layer |

- Where the stems have a larger area in a month than the leaves, theirs is
  taken. DHSVM stops at an overstory without leaf area, and a leafless forest
  still holds some rain and light back. The wood of the 14 sites is larger
  than these stems, 1.0 against 0.4. It is not taken, because DHSVM lets the
  same number transpire.
- The leaf area is that of the ground under the canopy, in Noah-MP and in
  DHSVM. In DHSVM an understory covers the whole cell (section 4), so Noah's
  cover of 0.27 to 0.80 for the classes without trees is not used.
- The albedo of a month lies between Noah's two numbers for a class, by the
  leaf area of that month.
- Mixed forest has the mean of the roots of deciduous and coniferous forest,
  woody wetlands those of deciduous forest, shrub those of Jackson's
  sclerophyllous shrubs, crops those of crops, and all others, the understory
  of a forest too, those of temperate grassland.
- The case does not hold the sealed surfaces of developed land: an impervious
  fraction above 0 needs more files than v0.1 writes. Their share of the
  basin is printed.
- One table for the whole country knows neither the latitude nor the height of
  a place, nor the age of a stand. The 14 sites lie from 32 to 46 degrees
  north. In April they have between none and 76% of their summer's leaves, in
  October between 11 and 82%. So each value that the user gives takes the place
  of the one here, by itself.

The default moisture thresholds are one number for every soil. That of the
understory, 0.1, is not above the wilting point of nine of the twelve texture
classes of 2.6. On such a soil the stomata stay open until the soil is at its
wilting point, and close at once; `forktail build` names each canopy layer
and soil of the basin where that is so.

**Burn severity.** `vegetation.burn` names a raster of a burn severity index,
such as RdNBR, and burn classes with the severity from which each holds. Any
number that grows with the burn will do, such as the share of bare soil in a
cell. A cell of the basin takes the mean of the raster over its area and with
it a burn class; a cell without a value there counts as not burned, and the
number of these is printed. A burn class says which canopy layers are gone and
which values are replaced, and so makes new classes, such as `forest_high`.
Without both layers the ground is bare, as it can be after a fire. Limits
and changes have no default: they depend on the index, the sensor and the
stand. One change serves every vegetation class it falls on. Where it
changes a canopy layer that a class does not have, as the overstory of
grass, that part is left out and told; where no class under that burn has the
layer, the build stops. The case before a fire and the case after it are two
builds.

**For DHSVM** the adapter writes the 28 keys of a class, of 35, that DHSVM
can read with the options of v0.1 (section 4). It refuses a class that would
stop DHSVM, and names two kinds that DHSVM takes in its own way: a class
whose name starts with glacier, and an understory without leaf area in a
month. DHSVM can also take the cover and the monthly leaf area of an
overstory from maps of their own (source: `InitTerrainMaps.c:547-549`);
v0.1 writes neither.

**Measured** on Chiwawa and Camp Branch, each with the rest of its present
input:

- With the values of the present input files in the configuration, the
  package writes the same numbers and the same map, and DHSVM writes the same
  output files, byte for byte, without the lines that it does not read.
- A table of four classes, one with both canopy layers, one with each alone
  and one with none, gives the same output whichever number a class has. A
  class that a burn makes gives the output of the same class from a map.
- In runs of one day the package refused what stops DHSVM and wrote what does
  not.
- With the limits of the three earlier scripts in `qgis_CA/`, the burn
  classes are those of their maps in every basin cell of Camp Branch.
- Without any canopy the flow from November to March is 24 to 40% higher on
  Chiwawa and the year within 1%; on Camp Branch the volume is 6% higher and
  the low flow 86%. Each run started from its own state.
- With Annual NLCD every cell of both grids has the class that the map has at
  its center, in two years on Chiwawa and three on Camp Branch. A second
  build that finds no network writes the same case. DHSVM runs to the end
  with all sixteen classes, and with the land cover of two years on each
  basin.
- The table for those classes changes the flow. Against the present
  vegetation, with the land cover of 2025, the year is 24% lower on Chiwawa
  and November to March 17% higher; with that of 2015 the volume of Camp
  Branch is 11% higher. With the season of the leaves of Noah-MP it was 15%.
- **What another map of the land cover does to the flow rests on a few
  numbers of that table.** With the map of 2017 in the place of that of 2015,
  30% of Camp Branch is grassland where forest was, and the volume is
  0.1% lower. With other published resistances for grass and forests, or
  the moisture threshold that the case has for its trees, it changes by
  -5.2 to +2.3%.
- **That is not what the fire of 2016 did.** Annual NLCD has no class for
  burned ground, so its grassland can be bare soil, trees that live on, or
  sprouts. The years before and after a fire are compared with the burn
  classes above and the user's own numbers, not with two years of this map.

### 2.9 Input file and states of DHSVM

Issue #56. Record: `docs/audit/input_set_2026_12_27.md`. The whole chain
against the present cases: issue #69, `docs/audit/end_to_end_2026_12_28.md`.

With the section `models.dhsvm` in the configuration, `forktail build`
writes a second folder next to the standard case. It holds the input file of
DHSVM and every file that this names, and DHSVM is started in it. Its paths
are relative, so the folder can be moved, and its place does not count for
the room that DHSVM has for a path (section 4).

| `models.dhsvm` | what it says |
|---|---|
| `time_zone_meridian` | the clock of DHSVM: 15 degrees for each hour that it is ahead of UTC |
| `gradient` | whether the water in the soil follows the ground or its own table |
| `variable_light_transmittance` | how much light passes a canopy: by its height and the sun, or by its leaf area alone |
| `constants` | sixteen numbers for the whole basin |
| `start` | `cold`, or the folder with the state files of an earlier run |
| `output` | which reaches, pixels and maps DHSVM writes out, and whether the state at the end. The one part that may be left out: then the outlets and that state |

None of the constants has a default. They depend on the basin or on the
forcing, and PNNL's examples hold some that were fitted. The example of
`forktail init` has 13 of PNNL's Chiwawa case, DHSVM's own numbers for two
that this case lacks, and a `Reference Height` of 36 m, as the case of Camp
Branch, where PNNL's has 75 m. They are not calibrated for another basin. The
build says so and names those that are PNNL's.

**The options that are the same for every case** are those for which the
other files are made: eight neighbors and 0 outside the basin (2.3),
stations only, also outside the grid (2.5), and a fixed attenuation of the
light (2.8). The rest is what v0.1 leaves out: shading, roads, stream
temperature, gaps in the canopy, sliding snow, and heat stored in the soil.

**Time.** The configuration is in UTC, and the input file on the clock of
DHSVM. A period that does not start on a step counted from midnight of that
clock stops the build. `Model End` is one step before the end of the period.
A map holds the values at the end of the step whose date it has, so a map for
a time is asked for with the date of the step before; the same goes for a
state, which is written at the end of the period only (section 4).

**The start.** At a cold start every soil holds its field capacity, there is
no snow, the canopy is dry and the channels hold 5 cm of water. That is a
guess, and the flow shows it for months. State files of an earlier run are
copied under the date of the start. Those that DHSVM would misread are
refused: another number of layers, another basin, another network. Those that
were made with other vegetation or another soil are told, because DHSVM
changes them without a word. A soil that holds less than no water is told as
well, and one that holds less than field capacity below the layers: no water
runs from such a cell to the next one until it has filled up.

**Measured** on Chiwawa and Camp Branch:

- With the numbers of the present input files in the configuration and their
  own state files, the package writes the whole input, and DHSVM writes the
  same output files, byte for byte, as with the input written by hand with
  the same shading and the same digits of the coordinates.
- PNNL's Chiwawa case has terrain shading (slope, aspect and shadows), which
  v0.1 leaves out. What that is worth cannot be read from the case as it is,
  for three things are wrong in it: it reads its weather three hours late, its
  first state holds old snow, and its maps of the shading lose a tenth of the
  sunlight. As it is, the year at the outlet has 4 to 7% more flow without the
  shading and the highest 1% of the steps 26 to 29% more, in the water year
  1971 (`docs/audit/check_report_2026_12_29.md`). With all three put right the
  year has 0.6% less, November to March 2.4% less, May 0.7% more and the
  highest 1% of the steps 3.9% more
  (`docs/audit/terrain_shading_2026_12_30.md`). In the mean of the water years
  1992 to 2013 it is 0.6% less in the year, 0.1% less in May and 2.6% more on
  the highest 1% of the days, and the daily NSE beside the gauge is 0.48
  without the shading and 0.50 with it. With the default values and PNNL's
  weather it is 1.4% less in the year and 7.1% less in May, the highest 1% of
  the days change by 0.2%, and the NSE is 0.51 without it and 0.53 with it.
  With AORC, in 1998 to 2003, it is 0.3% less in the year and 4.5% less in May.
  Against maps made from the DEM, without PNNL's programs, it is 0.8% less in
  the year and 6.8% less in May with PNNL's weather, and 0.1 and 4.2% less with
  AORC (`docs/audit/chiwawa_gauge_2026_12_30.md`).
- All three reference basins, from the boundary and the DEM on with one command
  and with either routing engine, run in DHSVM from the first to the last step.
  wader finds what was listed beforehand and nothing else (section 2.4).
- Such runs come near to the present cases when they have the same numbers for
  soil, vegetation and constants and start from their own states (T18). The
  flow volume differs by at most 4.45% on Chiwawa, from PNNL's case without
  terrain shading, 2.50% on Camp Branch, and 4.15% on Arrowwood, but for its
  smallest place, of 0.13 km2, where it is 5.79%. That is at the outlet and at
  three places inside, for the whole period, each year and November to March,
  with both engines. The 4.45% on Chiwawa is less flow, because PNNL's first
  state holds old snow that melts for years. Without that snow in it, 0.25% at
  most is left with pyflwdir. With GRASS the outlet lacks 1.2%, because 1.8% of
  the basin gives its water to no channel, and one place has 3.7% more, on 4.5%
  more land. On the two others the volume follows the area, at every reach of
  the network and within 0.5%, and the deeper cut of the channels moves the
  flow in time.
- A cold start is seen for 7 months on Chiwawa and for 13 on Camp Branch: so
  long until the flow of every later month is within 5% of a run that starts
  from the state at the end of the first one. The second and the third pass of
  Chiwawa differ by 0.5% in a month at most. One year is not always enough:
  with the default values the flow of a year that begins a year after a cold
  start is up to 0.9% below that of a run without a stop
  (`docs/audit/chiwawa_gauge_2026_12_30.md`).
- A run in two parts is not the run in one: two things are not in the state
  files (section 4). Parted at the step with the most rain of a month, the
  second part has 5% less flow in its first two weeks on Camp Branch; at the
  end of a dry time 0.2% less.

### 2.10 Data from public servers

`forktail build` downloads the elevations of 3DEP (T26), SOLUS100 (T12),
Annual NLCD (T14), AORC (T15), NLDAS-2 (T29) and, on request, the months of
PRISM (T30). The same holds for all of them (`forktail.downloads`):

- **Once.** What a request brings is kept in a folder of its own under
  `case.cache_dir`, by default `cache` beside the configuration. The name of
  the folder is made from every parameter of the request: product, version,
  address, files, and the part of the map. Its `record.json` says what was
  asked and when, what the server said of each of its files (size, checksum,
  version, day of change), and the SHA-256 of what was kept. The weather of
  AORC has a folder for each 144 hours, so a download that broke off goes on
  from there, and another period of the same basin fetches only the hours that
  it lacks.
- **The same case again.** A later build with the same request reads that
  folder and needs no network. Nothing is fetched again by itself, although
  the server may have other data by then: the build says on which day the
  data were fetched, and deleting the folder fetches them anew. A folder that
  is not as it was when it was fetched stops a build that needs it.
- **No corrections of coordinates from the network.** PROJ can fetch grids from
  cdn.proj.org for the way from NAD83, the system of most maps here, to WGS 84,
  and conda turns that on wherever its package `proj` is installed. Builds there
  stopped where the address cannot be reached, and gave a slightly other case
  where it can (run). So the package turns it off for its own process. NAD83 and
  WGS 84 then count as one, as they do without conda. At six places that is 0.05
  to 0.30 m off, and a DEM in NAD27 lies 2 to 6 m off. Where the grids are
  installed as files (`proj-data` of conda-forge) PROJ still takes them
  (`docs/audit/quick_start_2026_12_30.md`).
- **No silent fallback.** A server that is busy, or sends nothing, as that of
  Annual NLCD does now and then, is asked four times. After that the build
  stops and names the address; nothing half fetched is left.
- **No waiting without end.** A request to which nothing comes for a minute,
  or for 20 s where GDAL reads a part of a file, is given up and made again,
  four times at most.
- **What was read** is in the manifest of the case: version, address, day,
  the files on the server with their checksums. Where a product has a
  version whose checksums are known here, other files are named as such. The
  server of Annual NLCD has the newest version alone and does not name it;
  the case has the day and the checksum of what was kept.
- **What comes back is checked** before it is kept: that it is the product,
  the part and the year that were asked for, in the cells of the map, and
  holds only numbers that the product has. The server of Annual NLCD answers
  a request without a year with the newest map, and one that reaches beyond
  the map with a squeezed one, both without a word.
- The tests have a server of their own on the computer that runs them, and
  use no network.

NLDAS-2 alone asks who the user is (`forktail.nldas2`):

- **A token and no password.** NASA gives these data to everybody who signs in.
  The user makes a free account and, on its page, a token, which ends after 60
  days. The package never sees the password.
- **The token is in the environment variable `EARTHDATA_TOKEN` and nowhere
  else.** A configuration, a case and a cache are passed on, so the configuration
  has no key for it, and it is in no record, no case and no message. It goes into
  the head of the requests to that one service, and not along to another address
  that an answer may point to. What the service says of a request that it turns
  down is passed on without anything as long as a token.
- **Only a build that fetches needs it.** One that finds everything in the cache
  asks for no token. Without one, a build that has to fetch stops before it has
  asked for a series, and says how to make one.
- **Without an account there is no such series.** The files of each hour and NASA's
  other services ask for the same one. NOAA has the newest days without an account,
  but not the years before (looked up on 2027-01-01).

What is particular to the elevations (`forktail.threedep`,
`docs/audit/dem_2026_12_31.md`):

- **The map of 1/3 arc-second**, about 10 m, serves every size of a cell. A
  larger cell gets a mean in which its middle counts most (bilinear, as for a
  file of the user). The map of 1 arc-second is not the mean of it in 120 of
  150 tiles, but moved. Beside 1 m maps made from lidar it lies 11.4 m off in
  the median of 19 places and 16.4 m at most, and that of 1/3 arc-second 4.6
  and 5.8 m (run).
- **The day.** USGS puts a new file in the place of a tile when it has a new
  survey there, for half of the tiles in 2026. In the folder `current` of its
  server the file changes under the same name, so the package takes the files
  with a day in their names, of each tile the newest up to `dem.as_of`, or the
  newest that there is. The case names the day of each, and so does the first
  line of the build, also where it stops later. A build without `as_of` says
  which day gives the same map again. With that day in the configuration the
  next build takes the map that is kept.
- **The margin.** The map reaches `dem.margin_m`, 2,000 m, beyond the box
  around the polygon. The terrain of the three reference basins is the same,
  cell by cell, with 1,000 and with 5,000 m. For that the width of the mean is
  taken from the cells at the middle of the basin; GDAL would take it from the
  part of the map that is read. On land with many closed hollows the basin
  itself can be another one where the map ends elsewhere: of 64 basins that were
  drawn on a wider map two are not found again.
- **Where two tiles meet** both have the same 12 rows of cells. The build
  compares them in the basin and tells how far they are apart if that is more
  than 0.1 m, because there can be a step in the terrain. Where it finds no
  river for the polygon it compares them in the polygon. It mends nothing. Of
  150 pairs of neighbors 6 are more than 1 mm apart, 24.7 m at most.
- **No elevation, no case.** A polygon that lies partly in another country or
  in the sea stops the build.
- **At most 400 million cells of the map** are read, a box of about 180 by 180
  km. That takes three minutes and 6 GB of memory. A larger one is refused
  before anything is fetched, and from 50 million cells on the build says how
  much it fetches.
- A file of the user is read as before, and gives the same case byte for byte.

What is particular to PRISM (`forktail.prism`, `docs/audit/prism_2027_01_01.md`):

- **A file is sent twice in 24 hours** to one address on the internet, and then
  no more until they are over; who asks too often can be shut out. So a map is
  fetched once, one after the other, and tried a second time only where nothing
  came. The whole file of a month is kept, 60 MB, and not the part under the
  basin, because the next basin needs the same file.
- **A refusal comes as a page with the status of a success**, and so does the
  answer for a month that PRISM does not have. What is no map is not kept. The
  build says what the server wrote, and a later one goes on from there.
- **A map is made anew in each of the six months after its month.** The build
  tells of maps that were fetched before the last time.
- **The version** is in the file of each month, and the case names it. Until
  December 2020 the maps follow PRISM's mean of 1981 to 2010, from January 2021
  on that of 1991 to 2020, and the build tells where a period has both.

### 2.11 Input of EF5/CREST

Issue #74. Records: `docs/audit/ef5_input_set_2026_12_28.md`, and for snow
`docs/audit/ef5_snow_2026_12_29.md`.

With the section `models.ef5` in the configuration, `forktail build` writes
a folder `ef5` beside the standard case, and EF5 is started in it: `ef5
control.txt`. It holds the terrain (T10), a grid of precipitation, one of
evapotranspiration and with snow one of the temperature for every step, the
parameters that differ from cell to cell, and the state at the start if one is
given. The folder that EF5 writes
to is there as well, because EF5 does not make it. All paths are relative.
EF5 reads a path up to its first space (`Config.cpp:252-262`), so in this way
alone can the folder stand where another one has a space in its name (run).

| `models.ef5` | what it says |
|---|---|
| `snow` | `none`: all precipitation is rain, and the build says what share of it falls at 1 degC or below. `snow17`: EF5's own Snow-17 |
| `temperature_lapse_rate` | with snow: how the temperature changes with the height, degC/m |
| `parameters` | the eleven parameters of CREST and of the routing, each a number, a raster or `derived`; with snow the eight of Snow-17 too, each a number or a raster |
| `overland_manning_n` | roughness of the ground for a derived `alpha0`: one number, or one for each vegetation class |
| `start` | `cold`, or the folder with the state files of an earlier run |
| `output` | the discharge of the outlet or of every reach, and whether the state at the end. May be left out |

**Time.** EF5 has no clock of its own, so all is in UTC. A grid has in its
name the time at which its step ends (section 3.4). Precipitation is summed to
the step of the period and given in mm/h, the one unit that EF5 reads: it
looks only at what stands behind the slash.

**Precipitation on the grid** follows `forcing.interpolation`, as for DHSVM:
the nearest station or cell, or all of them weighted with the inverse square
of the distance.

**Evapotranspiration.** EF5 takes it ready-made, and so does wflow_sbm. It is
a part of the standard case, `reference_evapotranspiration`, at the stations
or cells of the forcing: what short grass that never lacks water gives off, by
the standardized equation of ASCE-EWRI (2005) for hours. It takes the six
variables of the case. The longwave radiation is that of the case and not an
estimate. The wind is brought to 2 m, so `forcing.wind_height_m` has to be
there. An hour below 0 counts as 0, and the build says how much that is. Steps
of more than six hours are refused: with means over 12 hours a year has 19%
less. `ke` scales it for the vegetation of the basin, and nothing here says
what it should be.

**Parameters.** None has a default. `derived` takes them from what DHSVM gets
as well:

| | from the case |
|---|---|
| `wm`, `b`, `fc` | soil layers: field capacity less wilting point times thickness; 1 / pore size distribution; vertical conductivity. This is the method of EF5's authors (Flamig et al. 2020, doi:10.5194/gmd-13-4943-2020) |
| `alpha`, `beta` | Manning's equation with the width, roughness and slope of the reach |
| `alpha0` | the same with the slope of the cell and `overland_manning_n` |
| `under`, `leaki` | Darcy's law for a soil full of water: lateral conductivity, the mean over the soil depth as it falls with depth in DHSVM, times slope / (porosity less field capacity) |
| the slope of a cell, in the last three | the drop to the next cell in the DEM over the distance. Where that one is not lower, on a flat or in a pit, the drop to the first cell on the way of the water that is, over the length of that way (after Pan et al. 2004, doi:10.1029/2004WR003069, who fill the pits first). The way ends in the first channel cell, at its bed, or where that bed is no lower, further down the channel |
| `th` | the channel cells of the network, as a grid, so that both models have the same channels. Not a key of the configuration |

They are calibrated for no basin, and the build says so. The parameter grids
of EF5's authors for the United States state no terms, so they are neither
bundled nor fetched nor used in an example; who has them names them as
rasters. They belong to cells of 1 km, and the form of `alpha` and `beta` has
to be looked at first (section 3.4).

`under` and `leaki` come as a pair, and so do `alpha` and `beta`. In every
step EF5 lets the share `leaki` of the interflow leave a cell and moves it at
the speed of `under`. But what leaves a cell beside a channel is in the
channel after that step, however slow it is. So `leaki` is the share that
Darcy's speed brings to the next cell in a step, and `under` takes what leaves
just that far. Both belong to the time step. At first `leaki` was 1 and
`under` alone had the speed. Then the cells beside a channel kept no interflow
at all, and the highest flows depended on how many of them a routing engine
makes. That was noticed after the first comparison with DHSVM had been seen;
no flow went into the new values.

The slope is not the one that EF5 takes for itself, which has a drop of 1 m at
least from cell to cell. That one falls out: `under` is divided by its root,
and EF5 multiplies with it again. Until the review of the first part Darcy's
speed had it too, and the interflow of gentle hillsides was too fast. Until
that of the second the way down from a level cell went on along the river, and
the cells beside a channel were too slow.

EF5's store of the interflow has no upper limit (section 3.4). Where much land
drains through a cell with a gentle slope, it comes to hold more water than the
soil has room for, which in DHSVM comes to the surface. The build counts the
cells where that would be so if all precipitation of the period became
interflow at its mean rate, and says so: 4 to 6% of the cells of Camp Branch
and 25% of those of Chiwawa. After a year EF5 has 1 to 3% and 22 to 23%. The
build changes nothing, for one number in a cell cannot do both, take in a storm
and let go what a full slope cannot carry (tried with `t20_limited_fc.py`, see
the record of snow). The flow needs a calibration of `fc`, `under` and `leaki`.

**Snow.** The temperature of a step is the mean over it, at the height of the
cell: that of the weather, and from there with `temperature_lapse_rate`, as
DHSVM does it (`LapseT.c:42-49`). EF5 has a lapse rate of its own, -0.0065
degC/m, but only for a grid on other cells than the DEM's
(`TempReader.cpp:83-103`). None of the eight parameters can be derived,
because nothing in the case gives them. The example has numbers from the table
of the National Weather Service for its forest (NWSRFS User Manual
IV.2.2-SNOW-17, 2004).

EF5's Snow-17 is not the published one (section 3.4), and the package does not
hide that: it writes the numbers of the user as they are, and the build says
what EF5 makes of them, with the numbers of the case. No two numbers make the
one season of the melt into the other, and a set that was calibrated with EF5
has the difference in it.

**Before EF5 starts**, `forktail build` and `run_ef5` read every file that
the control file names. They stop where one is missing, lies elsewhere than
the DEM, has a cell of the basin without a value or is no GeoTIFF of the one
kind that EF5 reads (section 3.4), or where a temperature is above 70 degC,
which is one in kelvin. A state is refused if it was made with another time
step: EF5 keeps the interflow in mm divided by the seconds of a step.

**Measured** on Camp Branch, water year 2017, 8,760 steps of an hour with the
weather of AORC, with both engines:

- What EF5 reads is what the case says, in every cell and step. A second
  program that uses nothing of this package computes the evapotranspiration,
  the water balance of CREST and the interflow of every cell from the case;
  EF5 has the same soil water within 0.006% of `wm`, the same runoff within
  its last digit, and in every cell the same interflow at the end within 0.3%.
  No water is lost: 0.0006% of the runoff at most.
- Beside DHSVM, both from one standard case and each from its own state after
  the year, EF5 has 16% more flow at the outlet: 534 mm go into the air where
  DHSVM has 625. From November to March it is 14% more. The highest 1% of the
  hours are 46% higher with pyflwdir and 29% with GRASS, and the daily flow has
  a Nash-Sutcliffe efficiency of 0.62 and 0.63 against that of DHSVM. With the
  station file and the calibrated soil of the present case, 2016 to 2018, the
  numbers are +17%, 0 to -1%, -42% and -47%, 0.51 and 0.48. Nothing was fitted,
  and no gauge says which of the two is nearer to the stream.
- Two thirds of the water that comes into the channels in EF5's highest hours
  have formed in the channel cells themselves, 6 to 7% of the basin. EF5 gives
  it to the channel in the same step, and no parameter changes that. In the
  melt of Chiwawa it is about a sixth.
- The change of `leaki` brought the models closer to each other in the first
  of these (0.35 and 0.09 before) and further apart in the second (0.69 and
  0.68 before). So the flow of DHSVM is no reason for it, and none against it.
- A cold start with soil half full is seen for 3 months in EF5 with pyflwdir
  and for 4 with GRASS, where DHSVM needs 5: so long until the flow of every
  later month is within 5% of the run from the state at the end.

**Measured with snow** on Chiwawa, the year of PNNL's example, 2,920 steps of 3
h with both engines, and on Camp Branch with the weather made 10 degC colder:

- What EF5 reads is what the case says. The water in the snow is that of a
  second program in every cell and step, within 0.02% of the most that the cell
  has in the year, and to the last digit where that program has numbers of 4
  bytes as EF5 does. No water is lost but what EF5 itself loses when snow gets
  ripe, 0.4 mm of 1,576.
- Beside DHSVM, from one standard case and each from its own state after the
  year, EF5 has 42 to 43% less flow, and it comes months late: 50 mm in May
  where DHSVM has 725. The daily flows have nothing in common, with a
  correlation of -0.1. The snow melts late, and what melts stays on the
  hillsides too long. With the snow melted as Snow-17 is published the
  correlation is 0.33, and with all interflow in a channel at once as well it
  is 0.84. What keeps the interflow back is that its store has no upper limit,
  and not that it is slow: by Darcy's law it is slow in DHSVM too. With the
  rain and the melt of DHSVM in the place of its own the daily flow of EF5 has
  a Nash-Sutcliffe efficiency of 0.29, with a limit for the store 0.94, and
  with ten times the speed on top of that 0.95 (the second program, by hand).
  Even with the published season the melt is later than that of DHSVM, 620 mm
  of snow at the end of May for 293. Its factors are those of a dense forest of
  conifers, and the trees of this case cover 15% of the ground. The volume
  stays 18% lower with the published season and a limit, for EF5 evaporates 625
  mm in this year where DHSVM has 223.
- So the input is right, and the flow is no use before a calibration (section
  7).

### 2.12 The check report

Issue #76. Record: `docs/audit/check_report_2026_12_29.md`. The reports of three
cases are in `docs/reports/`, one of them with a gauge.

`forktail report` writes `report.html` into the folder of the case: one file
with its maps and charts inside, for any browser and for paper. It is made for
someone who has not seen the work. Its first page says what the case is, what
of it is in order, what is not, and what nobody has looked at. Above the checks
it also says with what each flow is compared, whether that was measured, how
large the largest difference of a volume and of a month is, and with which
state a run begins. The first form had no such rows, and its reader found that
0.25% between two runs of a model looked like a proof that the model is right.
Ten parts follow: the basin and its outlet; the channels; soil, vegetation and
weather; what wader found; the runs; the flow; where the data come from; the
parameters; how to make it again; what this does not show. A part that cannot
be filled says what is missing.

**What it reads.** The standard case, for the basin, the channels, the soil,
the vegetation and the weather; the input of the models, `INPUT` and
`control.txt`, for their constants, options and times; and what both models
wrote. The manifest of the case says where a value comes from. That these
belong together is not taken for granted, for anybody can change a file after
the build. So the build keeps the SHA-256 of every file that it writes for a
model in `build.sha256`, and the report looks at each file again. Where one is
another one, the first page and each part that is of the build say so. The
build leaves two more files: `build.txt`, what it said, and `build.yaml`, the
configuration as it read it. With that one the report can tell which key was
changed since.

| `report`, which may be left out | what it says |
|---|---|
| `preparation` | how the files that the configuration names were made, and how the programs were installed if somebody wants to say it. Nobody else knows that. It can have paragraphs and lines to be copied |
| `wader` | the file with the answer of `wader check dhsvm INPUT --json`. The package neither imports nor starts wader (section 2.4) |
| `expected_findings` | what wader is known to find: the rule, how many errors and warnings, the words that wader has for it, and why it is accepted |
| `leave_out_days` | the days at the start of a run that no comparison of flows counts, 5 if nothing is said |
| `flows` | flows to set beside that of the case, each of another run or of a gauge: the file, its clock, the points, and a limit for a point that has one |

**The checks** on the first page have one of four words: passed, not passed,
not done, does not apply. The third is for what nobody knows: a model that has
not run, a flow that covers a part of the time, a warning that nobody has
looked at. The fourth is for a model that the case is not made for, and it
counts neither way. The report repeats what the build and wader looked at in
the input, and has no rule of its own for a value there. What it asks itself:

- whether a key of the configuration was changed since the build, and whether
  the input of each model is the one that the build wrote;
- whether a run came to the end of the time in the configuration, with its
  step, and whether a file of its input is newer than its output. None is
  newer where a file was another one while the model ran and was put back with
  its old time; the last part of the report says so;
- whether the output has the steps of the input and numbers that there can be:
  a flow is never below 0, nor 0 at the outlet in every step;
- the mass error of DHSVM without the rounding of its own sums, whether the
  lines of its balance add up, and what it complains of in the balance that it
  keeps for each cell;
- whether as much precipitation came into DHSVM as the weather of the case has,
  spread over the cells as DHSVM does it and with its change by the elevation:
  within 0.1% or 0.05 mm, whichever is more (0.0012% at most in the runs of T19
  of a year or more). With hundreds of thousands of cells that get the same,
  the sum of DHSVM can be further off for its rounding, and then its balance
  tells what came in, within the same limit;
- whether what runs into the channels of DHSVM leaves them at the outlets, but
  for the flow of the first step and for what they hold more at the end
  (section 4): within 0.01% or 0.005 mm, whichever is more. In 35 runs of 1 day
  to 3 years it was 0.0004% or 0.0005 mm at most. At first 0.05 mm were
  allowed, and a cold start of a few days can have less than that as its whole
  flow (fourth review). Before there was this check the page gave these two as
  the reason for any difference, and nothing on it was against a flow that is a
  hundred times too large (third review);
- what EF5 did not find, and whether it began with the state that the
  configuration names, or with none. It goes on without a grid of the state
  that is not there and says so in its log alone;
- of how many days or steps a comparison of flows is. One that has less than
  half of the run, or not all that it was asked for, is not done;
- whether the area at which channels begin passes the constant drop test. Where
  it fails, that is not done, because a map of the streams has to say whether
  the area is a mistake. It is not done either with fewer than five streams of
  order 1, or of higher orders.

wader has to be asked after the build and before the run, because a run leaves
output that `DHSVM-RUN-003` warns of. Its answer counts if it is about this
folder and no file of the input is newer. The report knows the 40 rules for
DHSVM that wader has at `ca3fdf2`. What an answer lacks of them was not looked
at, and that is not done. An error that is not listed is not passed, and a
warning that is not listed is not done. The first page counts those that are
listed too, and names their rules. A finding is the one that is listed if wader
says the same words of it. One that does not come, or comes in other words, is
not passed: it is another finding, or the list is wrong. So a new version of
wader that has other words for the same thing asks for a new list.

**The mass error of DHSVM** may be 0.1% of the precipitation or 0.5 mm,
whichever is more, without the rounding of DHSVM's own sums. DHSVM adds up all
cells in a number of seven digits, and what that sum of the water in the basin
is off at the end more than at the start, and that of the precipitation in the
whole run, stands in its balance as water that was lost or made: 1 mm in a
month of 20,000 cells, up to 44 mm on the way through a year of 780,000. The
report adds up the states at the start and at the end again, as DHSVM does it
and in double precision, and it knows from the case what fell
(`docs/audit/mass_error_2026_12_31.md`, decided by the maintainer on
2026-12-31). Before that the whole error was held against the limit. A month of
Cane Creek was not passed for its rounding, and a DHSVM that loses 1 mm in it
was passed. If the state at the end is not there, nobody can say how much is
rounding, and the check is not done, unless even the most that it can be
changes nothing. It is the same if other precipitation came in than the case
has, because somebody changed its file after the build. The 0.5 mm are not in
issue #76. They came when a run of ten days showed that a share alone does not
hold for a short or a dry run. At first it was 1 mm, and the review of the pull
request found that too much. Where a run passes only by the 0.5 mm, the page
says so.

**The area at which channels begin** (issue #94). Part 3 has the constant drop
test for the channels of the case and for other areas, 1, 1.5, 2, 3, 5 and 7
times each power of ten, from five cells on, as long as each group has five
streams. A stream is the whole way of one Strahler order. Its drop is
taken on the surface that the flow directions follow, and the stream that
leaves the basin does not count. The mean of order 1 is held against that of
all higher orders with Student's t and one variance; below 2 it passes, as in
the papers and in TauDEM. The least area that the report suggests is the place
that parts best the areas that fail from those that pass. That rule is one of
this package. The papers and TauDEM take the smallest area that passes, which
can be a low one that passes by chance among others that fail; the page says
whose rule it is and gives that area beside it. The test names no upper end. In
a small basin it lets areas pass that it refuses in a larger one of the same
land, and what is suggested there is smaller too; the page says both. What is
suggested can be too large as well (section 2.3), so part 3 calls a map of the
streams the better judge and says how to use one. With GRASS there is no
suggestion: it draws channels by an accumulation that the case does not keep.
The report changes neither the area nor its default.

**Flow.** At each point the report gives the volume of the whole time, of each
year, of November to March and of each month, the low and the high flow, and
the efficiency of the daily flow, as T18 has them. Both series are set on the
clock of the other flow and in the longer of the two steps. A limit holds for
the volumes. They say nothing of the days, so the first page has the efficiency
of the daily flow beside them. The flow of another run stands beside DHSVM, or
beside EF5 where the case has no DHSVM; a gauge stands beside each. EF5 beside
DHSVM has no limit, because neither is the truth. A flow of the configuration
cannot be called DHSVM or EF5, for these names stand for the models of the
case.

**How to make the case again** has everything in the order in which somebody
needs it. First what has to be there: the files that the configuration names,
how they were made in the words of the user, and the programs. Then the run
that leaves the state, if the case starts from one: its commands, its
configuration as the changes to the one that is printed, and its folder as it
is seen from that of this case. The report finds them through the `build.yaml`
that lies above the state. Then the commands of this case. Then what has to
come out, the checksums of the list of all input and of the output of the
models, for nobody could say before whether a case that was made again is the
same. And last the configuration. The run before stood behind the commands at
first, and the files and the script that makes them behind both; two readers
showed that whoever types what they read begins with something missing.

A build writes into no folder that is there. So the output of the run before
may have another name by now, or another place, and the commands of that run
alone leave no state where this case looks for it. The names in the two
configurations say which name it needs, and the last command, a `mv`, gives it
that one. A folder that has this name from an earlier time has to be moved away
first, and the page says so, for `mv` would put the output into it without a
word. Where the configurations do not say the name, as with a path from the
root of a disk, the page says that somebody has to write the place of the state
into the configuration. If the run before began with a state too, the page
names that one and does not tell how to make it (section 7). All commands, and
the table of what has to come out, have the output folder of the configuration
that is printed, and not the name that somebody gave it later, because the
build goes where the configuration says. If the file for wader's answer has a
folder of its own there, the commands make it, for nobody else does.

A version that is not out yet has one number for many commits, so the manifest
keeps the commit of the code (`commit.py`). git says it in a clone, and pip
where it took the package from a repository. A release from PyPI has the tag of
its version instead, such as `v0.1.0`. Where none of them is there, the page
says that the commit is not known. The manifest also says whether a file was
changed since, and whether the commit is one of this repository, where others
can get it, or one of a fork or of somebody's own. The acceptance takes a page
and the files that its configuration names, types what part 10 says, and
compares every file.

**What it leaves out.** No path from the root of a disk, no name of a user, and
no password or key in an address, because they name a person or a machine or
open a door. As names of users it knows that of the folder in `/home` or
`/Users`, that of who runs the command, and that of their home folder. Of a
path the last part is left, behind an ellipsis, but not if it is the folder of
a person, on whatever disk that is. Of an output that does not lie in the
folder of the configuration what is below it is left as well, as in
`…/out/dhsvm/INPUT`. An ellipsis that somebody wrote is a letter like any
other, and the path behind it is cut, as is one right behind the mark of a
list, `-/home/alice/dem.tif`. Section 7 has four kinds of names in which a path
is not seen, or not all of it. A key is found by the name of its
parameter, as in `?token=`; one that stands in the path of an address is not,
for nothing tells it from a folder. No comment of the configuration, which is
printed as the program read it. No time of writing, so that a second call
writes the same bytes. No script. What it does have are the places of the
weather, the precipitation and the flow. The command says so each time: whoever
passes a report on has to know that the terms of the data allow it.

**Measured** on four cases, each with both engines: a page has 137 to 336 kB
and prints on 20 to 26 sheets of A4. A second program reads the files of the
models itself and computed each of the 1,192 to 1,895 numbers in the tables of
a page again; none is another. The differences of flow are those of T18.
Thirty-five mistakes were made on purpose, such as a run that is stopped, a
grid that EF5 does not find, or an input that somebody changed between the
build and the run. The first page tells 34 of them by the word of a check. A
flow that is moved by 30 days stays passed, for the limits are on volumes, and
the efficiency of the daily flow beside the word tells it.

## 3. Measurements behind the plan

Made on 2026-12-23 and 2026-12-25 with the pipeline at `d806329`. Unless a
line says otherwise they come from the record
`docs/audit/chiwawa_ef5_2026_12_25.md` and its scripts in
`scripts/diagnostics/chiwawa_ef5/`, which are added by their own pull request.
Rows and columns count from 0.

### 3.1 The earlier pipeline on Chiwawa

PNNL's Chiwawa case: 90 m cells, 55,046 basin cells, 445.87 km2, one year
from 1970-10-01, first five days dropped. Only the stream files and
`Channel.State` change; the reference is a run on PNNL's network. Volume
difference in percent, year / November to March; each column adds one change
to the one before:

| point | as is | outlet fixed | and cut depth | and pyflwdir |
|---|---|---|---|---|
| basin outlet | -96.8 / -96.2 | -1.9 / -8.0 | -1.4 / +0.8 | -0.4 / +1.0 |
| interior, 259 km2 | -1.5 / -7.1 | -1.5 / -7.5 | -1.2 / +0.2 | +0.9 / +2.3 |
| interior, 113 km2 | -0.3 / -4.3 | -0.3 / -4.8 | -0.1 / +0.7 | 0.0 / +0.5 |
| interior, 30 km2 | +3.5 / -5.2 | +3.5 / -6.4 | +3.7 / +3.5 | -5.9 / -0.7 |

At the 30 km2 point the matched reaches drain 6 to 10% more or less than the
reference reach, hence the larger differences.

| finding | evidence | fixed in |
|---|---|---|
| The DEM is clipped before routing, so the main stem (92% of the basin) leaves the grid at (400, 250), 2.4 km along the river before the mouth at (418, 262). Three outlets in place of one | source: `run_hydrology_grass.sh:40-46`; run | T08 |
| The outlet check reports and does not stop | source: `network_files.py:24-28` | T08 |
| Soil and vegetation class 0 outside the basin: DHSVM looks up every cell and reads outside its table. Vegetation class 0 stops the model; soil class 0 changed no output on this case | source: `bins.py:47-52`, `InitTerrainMaps.c:318-322`, `613-618`, `664-668`; run | T12, T14 |
| The cut depth is the placeholder depth of the class table, 0.03 to 0.10 m. The year hardly changes; the winter flow drops by 5 to 8% | source: `channelclass_standalone.py:115-127`; run | T09 |
| `slope.py` compares its result with a QGIS reference file that a new basin does not have, and stops without it | source: `slope.py:43-54`; run | T08 |
| Channel slope is the mean hillslope: 5 to 6 times drop over length on reaches above 50 km2 (median) | source: `segments_from_raster.py:195-201`; run | T09 |
| Soil depth caps elevation at 1500 m and slope at 30 degrees. On Chiwawa 41% of the cells lie above the first and about 26% beyond the second; the median depth comes out at 2.3 m against PNNL's 1.4 m | source: `soildepth.py:50-52`; run | T13 |

Camp Branch shows the same two defects: two outlets, the second with 15.6% of
the flow (`docs/audit/tier_e_network_orientation_2026_09_22.md`), and a cut
depth of 0.10 m. On the clipped DEM pyflwdir gives one outlet that all 4,334
cells reach; for the unclipped DEM see `docs/audit/routing_2026_12_26.md`.

### 3.2 Routing before clipping is not enough

With the basin mask moved by one or two cells in twelve ways and routing done
on the whole DEM, clipping by the mask cut the main stem in 5 of 12 cases, for
GRASS and pyflwdir alike. One cell to the north is enough: the river leaves at
(400, 250) with 425 km2, returns, and leaves again at (418, 262). With the
basin derived from the outlet there was one outlet in all twelve, and the
basin matched PNNL's mask to 99.4% or better. That test used pyflwdir only.

With the polygon as the basin, 54,950 of 55,046 cells (99.83%) reach the
mouth, so "every cell drains to the outlet" can hold only for a derived basin.

### 3.3 What the cut-depth result does not show

PNNL's network is the reference here, and 85% of its own channel cells have a
cut depth of exactly 0.95 x soil depth. The comparison shows that the cut
depth causes the winter difference. It does not show that 0.95 x soil depth is
closer to real channels. On Camp Branch the default would change the cut depth
from 0.10 m to 2.0 to 3.1 m (median 2.6 m). T09 measured the effect: the volume
changes by less than 1%, but low flows rise and peaks fall by about a tenth
(`docs/audit/channels_2026_12_26.md`). The alternative is the channel depth from hydraulic
geometry, capped at 0.95 x soil depth.

### 3.4 EF5/CREST

| | `HyDROSLab/EF5` | `chrimerss/EF5` |
|---|---|---|
| last commit | 2019-08-29 (`d71621b`) | 2026-10-18 (`ac5b513`) |
| GCC 13 | builds only without `-Werror` | builds |
| mass-balance test, outlet / rain, four cases | 0.04 to 1.22 | 0.9997 to 1.0000 |
| license | public domain | public domain |

The plan uses `chrimerss/EF5@ac5b513` only.

- **DHSVM's UTM grid works as it is** with `PROJ=LAEA` and the outlet given by
  `CELLX` and `CELLY`. Uniform rain on an impervious basin: all cells reach
  the outlet, and the outlet volume is 0.9996 (Chiwawa) and 0.996 (Camp
  Branch) of the rain. Limits: no gauge in longitude and latitude, and no PET
  from temperature, which needs the latitude. So this package supplies PET.
- **Three mistakes pass without an error**, and each needs a check: GRASS
  direction codes passed off as EF5's own (flow is 0); a missing forcing file
  (read as 0; `missingQPE` counts precipitation files only, a missing PET file
  shows in the log alone, source: `Simulator.cpp:898-918`); and the impervious
  fraction `im`, which is a percentage when given as one number and a fraction
  when given as a grid (source: `CRESTModel.cpp:304-307`; run).
- **A forcing file carries the end of its interval**: EF5 moves the file time
  on by one step before the first reading (source: `Simulator.cpp:117-119,
  840-853`; run with daily PET, and with an hour of rain). With `FREQ=1m` a
  run that starts on 1 June reads July's PET (source).
- **More mistakes that EF5 does not stop at** (T20; each was made on purpose
  and run, `docs/audit/ef5_input_set_2026_12_28.md`):

  | mistake | what EF5 does | source |
  |---|---|---|
  | cells of the basin without a value in a forcing grid | no rain and no evapotranspiration there; no message, `missingQPE` 0 | `PrecipReader.cpp:77-105`, `PETReader.cpp:54-77` |
  | the same in the grid of a parameter | takes the number that stands for no data, times the number in the control file | `CRESTModel.cpp:313-371`, `KinematicRoute.cpp:449-493` |
  | a grid at another place with as many rows and columns | takes it cell by cell | `Grid.h:28-31` |
  | a GeoTIFF of another type than Float32, or in tiles | a forcing: a warning, and read as a missing file. A parameter: the run ends without a result, with status 0 | `TifGrid.cpp:95-110`, `Simulator.cpp:2307-2320` |
  | a GeoTIFF with PlanarConfiguration 2 (rasterio's `interleave="band"`), or in a compression that its libtiff does not know | every cell is without a value; no message, for it turns those of libtiff off | `TifGrid.cpp:37`, `171-177` |
  | a 0 in the grid of a parameter | reads 0.01 | `CRESTModel.cpp:313-327`, `KinematicRoute.cpp:449-465` |
  | `UNIT=m/h` | takes the numbers as mm/h | `Simulator.cpp:95-107` |
  | a state file that is missing | starts without it, with the soil water of `IWU` or with no water; `not found!` in the log | `CRESTModel.cpp:42-79`, `329-331`, `KinematicRoute.cpp:129-172` |
  | a path with a space | stops with status 1 | `Config.cpp:252-262` |

- **What the routing parameters mean** is not what the manual and Flamig et
  al. (2020) say. In EF5 a channel carries Q on the area `ALPHA` Q^`BETA`, and
  a hillside q at the depth `ALPHA0` q^0.6 (source: `KinematicRoute.cpp:
  277-300`, `348-406`; run: in steady rain 0.9998 of the water in the model by
  this form, 0.14 by Q = alpha A^beta). `ISU` and the state `kwr_IR` hold mm
  divided by the seconds of a step (source: `310-314`, `440-442`; run).
- **Interflow beside a channel**: a cell that drains into a channel gives it
  the share `LEAKI` of its interflow in every step, however small `UNDER` is,
  and a channel cell all of its own, with `LEAKI` 0 too
  (source: `KinematicRoute.cpp:310-341`, `541-592`; run). The store has no
  upper limit, so in a hollow it can hold more than the soil could: on Chiwawa
  in 22 to 23% of the cells after a year, and in one of them 23 m of water with
  pyflwdir and 43 m with GRASS. Where the way leads to no channel cell the
  interflow is lost at the outlet, without a message (run).
- **Snow-17 in EF5 is not the published one** (source and run, each with a
  short run on a valley, `docs/audit/ef5_snow_2026_12_29/snow_rules.csv`):

  | what EF5 does | source |
  |---|---|
  | The season of the melt factor has a parenthesis in the wrong place. The share of the way from `MFMIN` to `MFMAX` is 0.05 on April 1 and 0.10 on June 21, where Snow-17 has 0.59 and 1, and 0.31 on December 31, where it has 0.01. So `MFMIN` melts the snow | `Snow17Model.cpp:143-148` |
  | How fast snow gets colder depends on the length of a step: in steps of 3 h half as fast as in steps of 6 h, in steps of 1 h a sixth. `NMF` times 6 h / step undoes it | `Snow17Model.cpp:145-148`, `204-208` |
  | Where snow gets ripe that had to freeze some water first, `PLWHC` times what freezes is lost | `Snow17Model.cpp:276-286` |
  | It snows where the temperature is below 1 degC and nowhere else. No parameter says so | `Snow17Model.cpp:137`, `156-159` |
  | No melt from the ground, no patchy snow, no water on its way through the snow; and the evapotranspiration is taken from the soil as if no snow lay on it | `Snow17Model.cpp:132-336`, `Simulator.cpp:1381-1405` |
  | A missing file of the temperature, and a cell without a value, have 0 degC, and it snows there. The log names the file; nothing names the cell, and `missingQPE` stays 0 | `Simulator.cpp:867-917`, `TempReader.cpp:72-103` |

## 4. Rules for writing DHSVM files

| rule | evidence |
|---|---|
| The downstream ID of an outlet reach is 0, never -1: integers in table files have no sign | source: `tableio.lex:66`; run: -1 is read as segment 1 |
| No signed exponents (`1.0e-5`) in table files; the sign is matched before the letter | source: `tableio.lex:67` |
| A binary map holds exactly rows x columns values of its type. A short file stops DHSVM, a long one is not noticed | source: `FileIOBin.c:92-94` |
| Every cell of the grid, inside the basin or not, has a soil and vegetation class that exists | source: `InitTerrainMaps.c:318-322`, `613-618`, `664-668` |
| In every layer of a soil class porosity is above field capacity, and field capacity is not below the wilting point, as the 4-byte numbers DHSVM holds. DHSVM stops when porosity is below field capacity or the wilting point, or field capacity below the wilting point. With porosity equal to field capacity it goes on, and the water table depth divides by their difference | source: `InitTables.c:233-236`, `WaterTableDepth.c:128`, `137` |
| A layered line of a soil class (`Porosity` to `Thermal Capacity`) holds exactly as many numbers as `Number of Soil Layers` says; fewer or more stop DHSVM | source: `GetInit.c:311-327`, `InitTables.c:199-227` |
| Every soil class has as many layers as every vegetation class has root zones. The thickness of a cell's layers is the root zone depths of its vegetation class; the soil table only says how many numbers its lines hold. No line of the source compares the two counts | source: `InitTables.c:160-162`, `377`, `RouteSubSurface.c:212-213` |
| In the soil table the conductivities and `Maximum Infiltration` are in m/s, `Bubbling Pressure` and `Capillary Drive` in m, `Bulk Density` in kg/m3. A lateral conductivity given as a map is divided by 1000 when read; the value of the table is not | source: `UnsaturatedFlow.c:173-177`, `CalcTransmissivity.c:41`, `MassEnergyBalance.c:492`, `Desorption.c:43-46`, `CalcKhDry.c:43`, `data.h:430-438`, `InitTerrainMaps.c:295-298` |
| A state or a map with the date of a step holds the values at the end of that step. So a state from the middle of a run is one step ahead of its name, and a run that starts from it does that step twice. The one that DHSVM writes after the last step, with the date at which the period ends, has the right name; it is the only one that is written | source: `MainDHSVM.c:395-405`; run: the state with the date of a step has the bytes of the state at the end of a run that is one step longer, `docs/audit/input_set_2026_12_27.md` |
| `Aggregated.Values` and the file of a pixel hold the last step twice, the second time under the date at which the period ends. A sum over all lines counts it twice. `Mass.Balance`, `Streamflow.Only` and `Stream.Flow` have each step once | source: `MainDHSVM.c:395-405`; run: `docs/audit/input_set_2026_12_27.md` |
| The flow of the reaches in the first step of a run is in no file. The loop that writes their names into the first line of `Streamflow.Only` uses the list of them up, so the line of the first step has its date and no number, and `Stream.Flow` has only the totals of that step | source: `channel.c:613-624`, `633`; run: `docs/audit/m2_report_2026_12_28.md` |
| In `Aggregated.Values`, the means of the basin, two names of the first line have no number, `NetShort.Story3` and `LongIn.Story3`: the loops go one layer beyond the two that these have, and with the compiler used here (gcc 13.3) nothing is written there. So the numbers after `NetShort.Story2` stand one or two places before their names; from the end of a line the names fit back to `PixelNetShort`. The same step too far divides `LongIn.Story1` and `PixelNetShort` by the number of basin cells twice, there and in `Mass.Balance`: 0.008 W/m2 at a noon with 201 W/m2 of sunlight. DHSVM only writes these means and does not use them | source: `ExecDump.c:1224-1227`, `1295-1301`, `Aggregate.c:214-224`, `data.h:281-286`; run: 62 names over 60 numbers, `docs/audit/aorc_2026_12_27.md` |
| A small `Mass Error` at the end of a run of years can be DHSVM's own rounding. DHSVM keeps its numbers in single precision, and turns the moisture of each soil layer into a depth of water and back in every step. In three hourly years that made 0.25 mm of water on Arrowwood and 0.04 mm on Camp Branch; with these lines in double precision it is 0.03 mm or less, and the flow changes by 0.01%. So a few tenths of a millimeter in a run of years say nothing about the input | source: `EvapoTranspiration.c:162-171`, `MassBalance.c:81-87`; run: `docs/audit/end_to_end_2026_12_28.md` |
| The `Mass Error` of a larger basin can be the rounding of two sums. In every step DHSVM adds up the soil water of all cells, one after the other, in a number of single precision, and the balance takes the difference of two such sums. On Cane Creek, 21,675 cells with 1.4 m of water in the soil, the sum is near 30,000 m, where such a number has steps of 2 mm. The error is 1.1 mm after the first day and between 0.2 and 1.5 mm in every step after it. It does not grow with the time, and no water is lost: with this sum in double precision it is 0.001 mm after a month and 0.017 mm after a year, and the flow and the state at the end are the same byte for byte. It grows with the number of cells and with the water in their soil. On cells of 10 m, 195,232 of them, the same year ends with -4.53 mm, 0.31% of the precipitation, and has -7.66 to 4.85 mm on the way; with the sum in double precision -0.079 mm, and again the same flow. The precipitation of all cells is added up in the same way. Where it is the same in each of them it is rounded to the same side each time: a storm of 100.00 mm over 781,043 cells of 5 m is 98.93 mm in the sum of DHSVM, and as much is missing in its balance. The report takes both out before it judges the mass error (2.12) | source: `Aggregate.c:83`, `148`, `153`, `279`, `data.h:629`; run: `docs/audit/quick_start_2026_12_30.md`, `docs/audit/mass_error_2026_12_31.md` |
| Two things are not in the state files. The flow of water in the soil between cells starts at 0, so in the first step nothing runs downhill. The canopy has 0 degC in the first step for the longwave radiation under it, so under a warmer one less snow melts and more of the water on it evaporates. A run is parted in a dry time | source: `InitModelState.c:407`, `InitTerrainMaps.c:583`, `591`, `RadiationBalance.c:56`, `217-241`; run: `docs/audit/input_set_2026_12_27.md` |
| A state file has -9999 outside the basin, and in it for a canopy layer that the class of the cell does not have. DHSVM finds a map by its place in the file: with the state of a case with more layers it reads the wrong maps, without a message | source: `StoreModelState.c:189-196`, `211-218`, `InitModelState.c:97-99`, `FileIOBin.c:90-94`; run: PNNL's `Interception.State` for Chiwawa has -9999 in 12,207 of the 55,046 cells of the basin |
| Every reach has a line in `Channel.State`. A missing one stops DHSVM with status 55, and one that is not in the network is passed over | source: `ChannelState.c:86-87` |
| A state is changed when it is read. In the root zones, soil moisture below the wilting point of the lowest of them is raised to it. In the layer under them only a number below 0 is changed, to 0. The source means to raise that layer to field capacity, but reads the place after the last layer, which holds 0. As long as the layer holds less than field capacity, the water table is at the bottom of the soil and the cell gives no water to the next one. A state made for one soil table is another state under another table | source: `InitModelState.c:318-337`, `InitTerrainMaps.c:332-333`, `396-397`, `WaterTableDepth.c:128-133`, `RouteSubSurface.c:197-221`; run: `docs/audit/soil_state_2026_12_28.md` |
| In the basin, soil is deeper than the total root depth of the vegetation class | source: `CheckOut.c:137-145` |
| A line of the input file has at most 253 characters. DHSVM reads a longer one in pieces, as lines of their own, and as many pieces as the file has lines, so it never gets to the last line. It says nothing | source: `GetInit.c:431-438`, `getinit.h:16`; run: with one line of 254 characters the key in the last line is not found, `docs/audit/vegetation_2026_12_27.md` |
| Which keys a vegetation class needs depends on its canopy layers, on two options and on its impervious fraction. Seven of the 35 are never read with `Canopy radiation attenuation mode = FIXED` and an impervious fraction of 0, and are not written: `Hemi Fract Coverage`, `Clumping Factor`, `Leaf Angle A`, `Leaf Angle B`, `Scattering Parameter`, `Detention Fraction`, `Detention Decay`. `Canopy Gap Diameter`, which PNNL's example has, is not a key of DHSVM | source: `InitTables.c:271-306`, `355-615`; run: the same output without them, `docs/audit/vegetation_2026_12_27.md` |
| A line of a vegetation class holds exactly as many numbers as DHSVM reads from it: one for each canopy layer, the overstory first; twelve for a monthly value; one for each root zone | source: `GetInit.c:311-327`; run: a thirteenth monthly albedo stops DHSVM with status 51 |
| An overstory has a leaf area index above 0 in all twelve months. DHSVM tests all twelve at the start, whatever the period | source: `CheckOut.c:101-107`; run: 0 in December stops a run of one day in January, with status 255 |
| An understory may be without leaf area, but in such a month neither it nor the soil under it gives off water: the soil evaporates only where a class has no understory | source: `MassEnergyBalance.c:400`, `CanopyResistance.c:73`; run: DHSVM goes on, without NaN |
| The leaf area of a canopy layer is that of the ground which the layer covers: DHSVM multiplies it by the cover. An understory covers the whole cell | source: `InitNewMonth.c:124`, `InitTables.c:531`, `545` |
| The trunk space of an overstory ends at 0.76 of the height of the understory or above it; without an understory, at `Ground Roughness` or above | source: `CalcAerodynamic.c:115-128`, `constants.h:26`, `56`; run: 1.0 m above an understory of 1.5 m stops DHSVM with status 48, 1.2 m does not |
| `Reference Height` is above 0.76 of the tallest canopy. Below that the wind in the canopy comes out negative, below 0.63 it is no number, and DHSVM goes on: with 10 m over trees of 20 m, evapotranspiration and mass error are NaN, the exit status is 0, and the flow of the first day still looks right. `forktail build` asks for a height above the top of the tallest canopy | source: `CalcAerodynamic.c:102-103`, `131-137`; run: `docs/audit/vegetation_2026_12_27.md` |
| A vegetation class whose name starts with glacier, in small letters or capitals, is ice: where less than 1 m of snow water is left on it, DHSVM sets 5 m | source: `InitTables.c:344-351`, `MassEnergyBalance.c:314-320`; run: all 4,334 cells of Camp Branch on the first day |
| `Diffuse Radiation Attenuation` is the share of the diffuse light that passes the overstory. With `Canopy radiation attenuation mode = VARIABLE` DHSVM computes that share itself, from a leaf area that it never sets, and always gets 1; this package writes `FIXED` | source: `RadiationBalance.c:311-312`, `data.h:565`, `InitTables.c:433`, `InitNewMonth.c:140-149` |
| An impervious fraction above 0 needs a routing file for impervious surfaces, which v0.1 has no data for, so 0.0 is written | source: `InitTables.c:384-393`, `618-624` |
| The stomata of a canopy layer close between `Moisture Threshold` and the wilting point of the soil layer. A threshold that is not above the wilting point never limits them | source: `CanopyResistance.c:64-71` |
| Every cell of the grid has a soil depth that is a number. The map is read for every cell, and the test above is the only one: a depth that is no number is not less than or equal to anything, so it passes | source: `InitTerrainMaps.c:249-272`, `CheckOut.c:139-146` |
| The cut depth does not exceed the soil depth of its cell. DHSVM would replace it by 0.95 x soil depth, with a warning only | source: `channel_grid.c:297-301`; run: no such line in any run of `docs/audit/soil_depth_2026_12_27.md` |
| A channel cell drains the soil only while the water table is above the cut depth | source: `RouteSubSurface.c:272-275` |
| Routing uses bank height, roughness, slope and length of a reach. Class width is not used | source: `channel.c:311-314` |
| A cell can stand in `stream.map.dat` for several reaches. DHSVM divides its water among them by the length that each has in it. PNNL's map of Chiwawa has that at all of its 241 confluences, for every reach that meets there. This package writes a cell for one reach only, the one that begins at the confluence. So a short reach can have another flow than that of PNNL's network, though both run in the same cells | source: `channel_grid.c:498-516`; run: `docs/audit/end_to_end_2026_12_28.md`, "Every reach" |
| Width x length of a record in `stream.map.dat` is at most the area of the cell. It is the share of the cell that is channel: of its rain that much goes straight into the channel. Beyond 1 the share of soil is negative, and a Release build goes on with wrong flows | source: `DHSVMChannel.c:285-286`, `CutBankGeometry.c:114-115`, `MassEnergyBalance.c:466-468`; run |
| The output directory exists, ends with `/`, and its path has at most 80 characters: `failure_summary.txt` is appended in a 100-byte buffer | source: `InitDump.c:70`, `97`; run |
| Reach IDs are at most 65535 (`unsigned short`) | source: `channel.h:16` |
| No record in `stream.map.dat` has length 0; the outflow would be NaN | reported: wader `DHSVM-NET-007` |
| Relative paths in the input file start at the folder DHSVM is started from | reported: wader |
| 24 hours are a multiple of the time step, and the start falls on a step counted from midnight | source: `Calendar.c:403-414` |
| `Time Step` has the digits of a 4-byte float. DHSVM multiplies the hours with 3600 and drops what is behind the point: a third of an hour is 0.33333334, and 0.333333 is 1199 s | source: `InitConstants.c:513-523`; run: with 0.333333 DHSVM stops with status 7, `docs/audit/input_set_2026_12_27.md` |
| An option or a constant that is missing stops DHSVM with status 51, but for five of which it has a number of its own: `Precipitation Separation`, `Snow Statistics`, `Routing Neighbors`, `Max Surface Snow Layer Depth` and `Fresh Snow Albedo` | source: `InitConstants.c:68-102`, `127`, `600`; run: each line of an input file left out in turn, `docs/audit/input_set_2026_12_27.md` |
| `Rain Threshold` is not above `Snow Threshold`. Precipitation is snow at or below the first and rain at or above the second, which is asked first, so the other one would not count | source: `MakeLocalMetData.c:287-301` |
| `Snow LAI Multiplier` has to be there and is used nowhere | source: `InitConstants.c:542` |
| `Model End` is the start of the last step: the loop runs while the time is before or equal to it. `period.end` is the end of that step, so `period.end` minus one step is written | source: `MainDHSVM.c:266-267`; reported: exactly eight 3-hour records and the end of the day as `Model End` stop DHSVM with status 23 |
| `Precipitation Multiplier` in `[CONSTANTS]` is not a key of DHSVM. It reads `Precipitation Multiplier Map`, a number or a map; without it no correction is made. `CA.dhs.template` has the first, from PNNL's input file, so its 0.00015 does nothing. Under the name that is read, 0.00015 raised the rain of a month on Chiwawa from 65.8 to 73.6 mm | source: `InitConstants.c:605`, `730-735`, `LapseT.c:73-74`; run: with `CA.dhs.template` the log of the Camp Branch runs of T09 says "No input of precipitation multiplier map - no correction is made"; reported: the Chiwawa numbers, review of #41 to #48 |
| The stores in `Mass.Final.Balance`, such as `Initial Storage`, are without the water in the part of the soil that a channel takes away. The moisture in the state files, over the depth of the whole soil, comes to more, and wader sums it so (`DHSVM-STA-003`, `DHSVM-STA-004`): 335.76 mm beside 332.15 mm on Chiwawa, 601.24 beside 596.47 mm on Camp Branch. DHSVM also adds up all cells in numbers of 4 bytes, which is up to 0.2 mm of that on Chiwawa's 55,000 cells | source: `Aggregate.c:148-153`, `CutBankGeometry.c:93-122`, `MainDHSVM.c:250-257`; calculation: `docs/audit/check_report_2026_12_29.md` |
| `ChannelInt` in `Mass.Final.Balance` is what runs into the channels and not the flow at the outlet. Between the two lie the flow of the first step, which no file has by reach (the first line of `Stream.Flow` has the sum of all outlets), and the change of the water in the channels from the first state to the last. So a flow that is not that of the run shows (section 2.12) | calculation: within 0.012 mm in 35 runs of 1 day to 3 years, `docs/audit/check_report_2026_12_29.md` |
| A forcing record carries the time at which its step starts. DHSVM takes the record with the date of the step, passes over earlier ones, and stops when that date is missing. It pairs the record with the sun of the interval that starts there | source: `ReadMetRecord.c:60-82`, `InitNewMonth.c:270-277`, `CalcSolar.c:136-190`; run: an hour of rain, and a missing record, which ends the run with status 23, `docs/audit/forcing_2026_12_27.md` |
| A forcing record has six numbers after its date: air temperature in degC, wind in m/s, relative humidity in %, shortwave and longwave radiation in W/m2, precipitation in m. That holds with `Precipitation Source = STATION`, `Wind Source = STATION`, `Sensible Heat Flux = FALSE`, `Precipitation Separation = FALSE` and neither lapse rate `VARIABLE`; with others DHSVM takes more or fewer | source: `ReadMetRecord.c:84-151` |
| No number of a forcing record stands for a missing value. DHSVM cuts relative humidity to 0 to 100, shortwave to 0 to 1380 and negative precipitation to 0, with a warning in its log. A longwave outside 0 to 1800 gets the warning alone, and temperature and wind are not looked at. Of a -999 in one record only that in the temperature stops it | source: `ReadMetRecord.c:87-118`; run: `docs/audit/forcing_2026_12_27.md` |
| Below 0 degC DHSVM takes the relative humidity as one over ice. The pressure of saturation that it multiplies it by has a factor there, 0.95 at -5 degC, 0.91 at -10 and 0.82 at -20. Relative humidity over liquid water, as WMO defines it (WMO-No. 8, annex 4.A) and as stations report it, so gives the air about that much less vapor. It is written to DHSVM as the case has it | source: `SatVaporPressure.c:66-76`, `MakeLocalMetData.c:315`, `322`; run: what it is worth, `docs/audit/aorc_2026_12_27.md` |
| In a step in which DHSVM's own sun does not rise the shortwave of every station is set to 0. So a forcing read with the wrong clock also loses radiation: with one of PNNL's Chiwawa tables, whose stamps mark the end of an interval, 5% of the shortwave | source: `GetMetData.c:46-58`; run: `docs/audit/forcing_2026_12_27.md` |
| DHSVM keeps the file of every station open, so at most 1,000 stations are written | source: `InitMetSources.c:192`; run: with 1,024 open files allowed 1,000 stations run and 1,100 stop with status 3, `docs/audit/forcing_2026_12_27.md` |
| `Outside = TRUE`: with `FALSE` a station outside the grid of the DEM is left out without a message | source: `InitMetSources.c:194-202` |
| A station in the row of cells just south of the grid, or in the column just east of it, passes for one in the grid, and DHSVM reads its maps past their end. For the row that ends the run with a segmentation fault. Such a station is written one cell further out | source: `InitInterpolationWeights.c:70-79`; run: `docs/audit/forcing_2026_12_27.md` |
| The elevation of a station is the height for which its series is made; the lapse rates start there. In station mode DHSVM takes it from the input file, in its mode for gridded forcing from the DEM | source: `InitMetSources.c:185`, `MakeLocalMetData.c:135-137`, `InitInterpolationWeights.c:36-38` |
| With `Interpolation = INVDIST` the weights are whole numbers of 255, and a cell divides by their sum. Of 510 or more stations at one distance every weight is 0, and DHSVM stops at a temperature that is no number | source: `CalcWeights.c:126-137`, `MakeLocalMetData.c:125-134`; run: status 47, `docs/audit/forcing_2026_12_27.md` |
| The wind of a station is the wind at `Reference Height` | source: `CalcAerodynamic.c:28-33`, `102`, `136` |
| The model clock is the standard time of `Time Zone Meridian`; the clock of this package is UTC | source: `CalcSolar.c:62-76` |
| The sun of DHSVM is not on time: line 76 takes the equation of time away where it has to be added. Its noon is up to 33 minutes late, around November 1, and up to 29 minutes early, in mid-February. No entry of the input file corrects that | source: `CalcSolar.c:66-76`; run: the function alone, for every day of a year, `docs/audit/m2_report_2026_12_28.md` |
| The albedo of snow falls with its age, which DHSVM counts in steps and stops at 365 of them: with hourly steps after 15 days | source: `MakeLocalMetData.c:333-336`, `CalcSnowAlbedo.c:43-61` |
| The path of the initial state folder, with its closing `/`, has at most 85 characters | source: `InitModelState.c:77-80`, `settings.h:94` |
| No road files in v0.1: a misplaced parenthesis keeps this version from reading road classes | source: `DHSVMChannel.c:107-108`; reported |
| Every cell of the mask needs a way to a channel cell along DHSVM's own flow directions. DHSVM reads none: it takes them from the DEM by steepest descent, counts a level neighbor as downhill, and lets a pit give to its lowest neighbor. Where cells pass the water round on a flat or in a pit, it stays on the ground unless one of them has a channel. DHSVM gives no message and ends with status 0. PNNL's Chiwawa case has 147 such cells, 0.27% of the basin. `forktail build` checks this and stops (section 2.3); the check holds for `Routing Neighbors = 8`, which the input file has to set. An elevation of exactly 0 m inside the basin is taken for a cell outside, so its neighbors pass over it, except a pit; the check follows that too | source: `SlopeAspect.c:178-227`, `264`, `282-308`, `RouteSurface.c:61-114`, `DHSVMChannel.c:240-251`; run, without the case of 0 m: `docs/audit/chiwawa_flows_2026_12_26.md`, `docs/audit/stranded_water_2026_12_27.md` |

DHSVM has no dynamic vegetation in this version. Land-use change over time
means consecutive runs linked by state files; that is left for v0.2.

## 5. Reference basins

| basin | role |
|---|---|
| Camp Branch (CA) and Arrowwood (AR), North Carolina | small, rain-dominated, observed; regression against earlier results |
| Chiwawa, Washington | large, snow-dominated, with PNNL's network and run, and USGS gauge 12456500 about 0.1 km from the model outlet (440 km2 against 446 km2); compared with it in the water years 1992 to 2013 (`docs/audit/chiwawa_gauge_2026_12_30.md`) |

A flat basin is left for v0.2. For gauge data use `api.waterdata.usgs.gov`;
the old WaterServices interface ends on 2027-02-22.

## 6. Related tools

HydroMT builds wflow and other models; MAF covers MESH, SUMMA and HYPE;
SYMFLUENCE covers many models but not DHSVM; EF5-builder-toolkit and AQUAH
prepare EF5 or CREST. Supporting several models is therefore not new by
itself. What this package adds is DHSVM, and finished cases that an
independent checker and the real model have both been through. This rests on
public descriptions, not on a systematic review.

## 7. Open questions

| question | needed for |
|---|---|
| Forcing and DHSVM input file of Camp Branch and Arrowwood: not in the repository; the maintainer has them | T09, T18, T20 |
| The table for the classes of Annual NLCD is put together from the tables of two other models, three papers and one example case. Only the season of three forests was compared with measurements, and it was changed for that; a class has the same season everywhere. The leaf area of shrub, grass, pasture, crops and wetlands without trees was not compared. The largest month of deciduous forest, 4.7, and of woody wetland, 3.5, is still that of Noah-MP and was not chosen again; mixed forest is the mean of evergreen and deciduous forest and went from 4.3 to 4.4. The understory of a forest has 3.0 all year, where the photographs of 14 sites have 1.0 to 1.3 in summer and about 0.1 in November and March, with next to none taken between; to lower it alone would leave the forest floor without its evaporation. The light under the trees does not follow the leaves, because `light_extinction` has the same number in every month; with `variable_light_transmittance: false` it does, and then, over that understory of 3.0, the leafless months need the area of the wood, 1.0, and not 0.4 (`docs/audit/leaf_area_2026_12_29.md`) | any use of the default values beyond a first run |
| October of deciduous forest, 2.5, is an upper limit. The photographs count leaves that have turned, and DHSVM lets every leaf transpire. The leafless months were chosen by the water that they give off, and October by the area that was measured, because no data here say how many of its leaves still transpire. With October as it was before, 1.4 and in mixed forest 2.2, Camp Branch with the weather of AORC has 0.8% more flow in the water year 2017 and 3.4% more from November to March (`docs/audit/leaf_area_2026_12_29.md`) | the flow of the fall in deciduous forest |
| The leaf area of mixed forest in winter, 45% of that in summer, follows from taking half of it for evergreen forest with 4.0 all year. It was not measured: the four mixed forests of the data have 10 to 45%, 30% in the mean, and that in April, before the other trees have leaves. None was visited in winter. With a third of conifers, which gives 30%, the same case has 1.3% more flow; with a sixth 2.6%, and 5.4% more from November to March. What is needed is the share of conifers in the basin (`docs/audit/leaf_area_2026_12_29.md`) | a basin with much mixed forest |
| The sixteen default values of a canopy come from one example case, for every class; nobody measured them for another stand | any use of the default values beyond a first run |
| The soil table was taken from WRF's file and not compared with Cosby et al. (1984). The eight values that no texture table gives come from one example case, for every class | any use of the default values beyond a first run |
| The default conifers probably use too much water. On Chiwawa, three quarters evergreen forest, 559 mm a year evaporate with the default values and the weather of AORC, and 683 mm with PNNL's, which has 37 mm more precipitation and is colder. Of that the trees transpire 325 and 405 mm. The models of the USGS for two basins nearby have 424 and 485 mm in all (*reported*). The least resistance of the conifers is Noah's, 140 s/m, where Kelliher et al. (1995) have 175, and they cover 95% of a cell. In the water year 1992, with PNNL's weather, they evaporate 720 mm in all; with the resistance of PNNL's trees, 666 s/m, alone it is 519 mm, with their cover of 15% alone 412 mm, with PNNL's soil 638 mm, with PNNL's whole vegetation 381 mm and with all of PNNL's values 326 mm. The gauge chooses none of them, because the precipitation there is less certain than that (`docs/audit/chiwawa_gauge_2026_12_30.md`). A value is to be chosen by what was measured for the class, as the leaf area was | any use of the default values in conifers |
| Terms of the EF5 parameter data sets. EF5-US-Parameters v1.0.0 states none (its page, read on 2026-12-28). It is not used here; its authors could be asked | a comparison with published parameters |
| `ke`, `im` and the overland roughness of EF5 have no data behind them in this package | any use of EF5 beyond a first run |
| EF5 has one speed for the interflow of a cell, and the derived one is that of a soil full of water. DHSVM's is 0.2 to 0.5 times as fast while the water table is deeper than 0.5 m. With the slower one the flow of the whole time was 0.4 to 2.5% lower, and that of days of low flow 62 to 174% higher (`docs/audit/ef5_input_set_2026_12_28.md`) | the low flow of EF5; a calibration of `under` and `leaki` |
| EF5's interflow stays on the hillsides too long, because its store has no upper limit. With the derived `fc`, `under` and `leaki` it holds back about half of Chiwawa's runoff of a first year, and the flow of the melt comes months late. The snow melts later than DHSVM's too, even with the published season (`docs/audit/ef5_snow_2026_12_29.md`). Both have to be mended, the melt first: with a late melt a faster interflow looks better, and one error makes up for the other. An `fc` that is no more than what the slope below can carry with a full soil keeps every cell within its soil and helps on Chiwawa, but on Camp Branch a storm then runs off at once | any use of EF5's flow where it rains or thaws for long; EF5 beside the gauge of Chiwawa, which T23 did not try; a calibration of the melt factors, and then of `fc`, `under` and `leaki` |
| The slope in EF5's `under`, `leaki` and `alpha0` jumps between a level cell and one that falls by a few mm: the first has the slope of the way down, the second its own small one, and its water hardly moves. On Chiwawa that is 19 cells with pyflwdir and 76 with GRASS, and the 19 are worth 0.07% of the flow (`docs/audit/ef5_snow_2026_12_29.md`). Not tried on a flat basin | EF5 on gentle land |
| The terrain of AORC from 2016 on is smoother than the land, so in steep land its temperature is off by a degree or more in a cell. The build says by how much the heights differ and changes no number. AORC names neither the terrain nor the lapse rate it used, and the rate that fits best changes from year to year: 0.30 to 0.40 degC for 100 m. With the stations at the heights of that terrain and 6.5 K/km from there, the flow of the water year 2017 changes by -0.8% at the outlet of Chiwawa and by -2.5% at that of Camp Branch. In Chiwawa's snow it moves in time: +7.2% from November to March, +26% in the highest 1% of the steps, and a Nash-Sutcliffe efficiency of 0.79 of the daily flow between the two (`docs/audit/aorc_2026_12_27.md`, and with the leaves of the forests as they are now `docs/audit/leaf_area_2026_12_29.md`) | a comparison of years before and after 2016; any snow basin after 2015 |
| Relative humidity in frost. Stations report it over liquid water, and AORC's is made so; DHSVM takes it over ice (section 4). With the numbers that give DHSVM the vapor of AORC, the flow of the water year 2017 changes by +1.7% on Chiwawa and +0.1% on Camp Branch, and the largest snow by +2.7% and +3.5%. To convert it for DHSVM changes the present cases too, and for a file of the user it has to be known which of the two it holds | a basin with cold winters |
| The wind of AORC. It is that at 10 m above the ground, and DHSVM takes it as that at `Reference Height`, 36 m in the example. A logarithmic profile over short grass has 1.20 times as much wind there. With that, the flow of the water year 2017 changes by -2.5% on Chiwawa and by -2.2% on Camp Branch, and the highest 1% of the steps by -7.4% on Chiwawa. AORC names no surface for its wind, and over a forest the profile is another one, so to convert it needs a choice (`docs/audit/m2_report_2026_12_28.md`, and `docs/audit/leaf_area_2026_12_29.md` for the numbers). The gauge of Chiwawa cannot make it: 2.5% is little beside what the precipitation of AORC is short of there (`docs/audit/chiwawa_gauge_2026_12_30.md`) | use of AORC with DHSVM |
| The precipitation of AORC is too low on Chiwawa, by 8% against PRISM's newest mean and by 20% against its oldest (section 2.5), and the build says nothing of it. On request it is brought to the months of PRISM (T30). There these fit the measured flow since 2010 alone: in the water years 1992 to 2010 they leave 213 mm a year to evaporate, as AORC does with 216, and in 2012 to 2024 504 mm, where AORC leaves 269. The build could set the mean of the case beside PRISM's newest mean and tell; that of 1981 to 2010 is no test, because until 2015 AORC is made with it. Not tried | the user guide, T24; any use of AORC behind the crest of a mountain range |
| The months of PRISM step where a gauge begins or ends, and one gauge can make a month of a small basin. On Chiwawa the map has 0.57 to 0.61 times as much at Trinity as at the next gauge until 2009, before Trinity is in it, and about 0.8 times since 2011. On Camp Branch a gauge on a summit 2 km away is in 65 of 171 months, and in January 2017 PRISM has more than twice what AORC has. The file of each month lists the gauges, so the build could tell when those near the basin change. Not done | any comparison of years with the months of PRISM |
| DHSVM with `Routing Neighbors = 4`, its default, splits the water of a cell between at most two neighbors (`SlopeAspect.c:135-177`). The check of section 2.3 is for 8. With 4 and PNNL's network 280 cells of Chiwawa, 0.51%, have no way out at all, and 0.87% of its water reaches no channel (review of M2, not repeated here) | a case that sets 4 |
| Terrain shading (slope, aspect and shadows). DHSVM reads maps of it for each month and each step of the day. v0.1 leaves it out, so every cell gets the sunlight of flat, open ground. For the flow of all of Chiwawa that is worth little once the maps keep the light (section 2.9). In small streams inside it the season moves: 28% of the reaches that drain 1 to 10 km2 have over 20% more or less flow in May of the water year 1971. A small basin can face one way as a whole: Camp Branch, 3.4 km2 that face southeast, has 2% more flow in a year without it, and with the light turned as if it faced north 3 to 5% less. PNNL's repository has two programs that make such maps (`DHSVM/program/make_shade_maps_bin.c`, `average_shadow_bin.c`), but not as they are: their maps lose a tenth of the sunlight, and with them the default values fit the gauge worse than with none, with a daily NSE of 0.47 in place of 0.51. The places that have to be mended are in `scripts/acceptance/t23_runs.py` (`MENDED`); `make_shade_maps_netcdf.c`, which does what the first program does for another format, has the same four mistakes, in lines 291, 647, 674 to 676 and 695. What maps of this package would need is in `docs/audit/terrain_shading_2026_12_30.md`, with a function that makes them (`own_maps` in `scripts/acceptance/terrain_shading.py`) | terrain shading, after v0.1 |
| Authorship and acknowledgments | T25 |

**From the review of M2, for later.** The review of the pull requests 57 to
67, on 2026-12-27, found what had to change before they are merged, which is
done there, and these points that can wait. What is marked with (review) was
measured in it and not repeated here.

| point | needed for |
|---|---|
| Water that has no way out can get one without a change of the DEM: one more record in `stream.map` for a cell of each loop, to the nearest reach. With 6, 8 and 12 of them, for the three networks of Chiwawa, no cell is left without a way. In a year with GRASS's network the water on the ground at the end falls from 48.21 to 0.15 mm, the flow at the outlet rises by 3.8%, and the mass error is -0.028 mm. The water enters a reach 90 to 382 m away, and once 726 m (review). The package only checks (section 2.3). The quick start repairs the DEM and does not offer this: it changes a file that the build wrote, and it helps DHSVM alone | a basin whose DEM has to stay as it is |
| The first state of PNNL's Chiwawa example has 57.9 mm of water on the ground, 25.8 million m3, of which 99.9% is in 34 cells, up to 433 m deep. They are the cells that have no way out with four neighbors, so the state was probably made with four; the example runs with eight, and 53 mm leave in the first five days, most of the flow of the first month (review). In 3,130 of the 55,046 cells of the basin the same state has less than no water in the layer under the root zones, down to -548 m3 for each m3 of soil. DHSVM takes that for 0 without a word. In these and in 8,980 more the layer has to fill up to field capacity before the cell gives water to the next one. Were it full from the start, the outlet would have 1.6% more in the year and 6.0% more from November to March; after the year it is full in all but 5 cells (`docs/audit/soil_state_2026_12_28.md`). So T18 compares runs from their own states after a full year | T18 |
| A reminder where the moisture threshold of a canopy layer is above the field capacity of a soil that it has roots in. The default of an overstory is 0.3, and sandy loam holds 0.222 at field capacity: there the stomata are open to 61% (`CanopyResistance.c:68-69`). The build tells only of a threshold that is not above the wilting point. The quick start says it, section 9; the build does not yet | any use of the default values |
| A gap in the rain is filled by a straight line, as one in the temperature is, and that adds rain. After an hour of 5 mm and before a dry one, a gap of 25 hours gets 62.5 mm. The build says how many hours it filled, and should say how many mm | the first use of `fill_gaps_up_to` with rain |
| A gap that begins and ends at midnight UTC has the afternoon on both sides in the west of the United States, and the straight line between them gives the nights the longwave radiation of the afternoon. In three gaps of AORC on Chiwawa that is 18 to 62 W/m2 more than in the four days before and after (`docs/audit/chiwawa_gauge_2026_12_30.md`). A line through the same hour of the days on both sides would keep the course of the day | a period with a long gap in the melt |

**From the second review**, of the same evening. It found nothing left to
change before the merge, and these points for later:

| point | needed for |
|---|---|
| `tierE_compare_CA.py` and `tierE_compare_AR.py` in `scripts/diagnostics/tierE_dhsvm/` give the columns of `Aggregated.Values` the names of its first line, so what they name after `NetShort.Story2` is one or two columns off (section 4). No record has a number from such a column | the next use of these two scripts |

**From the reviews of the check report (T19)**, of 2026-12-29:

| point | needed for |
|---|---|
| The precipitation that EF5 used. The report compares that of DHSVM with the weather of the case, and not that of EF5, which writes it into `output/ts.outlet.crest.csv`: 1,187.44 mm beside the 1,187.42 mm of the case on Camp Branch with AORC. An EF5 whose library cannot unpack a file takes every cell for dry and says nothing (section 3.4). The first page then has a flow of 0, not done, and no row that names the precipitation. If the files were others only while EF5 ran, it has nothing (review) | the next change of the report |
| A comparison of flows whose daily NSE is below 0, or whose drainage area is not that of the place, is passed if the volumes are within the limit. Both numbers stand beside it, and the reader has to see them. The first report with a gauge sets no limit for the flow, so this did not come up there (`docs/audit/chiwawa_gauge_2026_12_30.md`) | the first limit for a flow beside a gauge |
| The first page of a report says that nothing is out of order also where the flow is far from that of a gauge, if nobody gave a limit: that of Chiwawa in 2013 is 47% too low (`docs/audit/chiwawa_gauge_2026_12_30.md`). The table below says so, and the bold line does not | the next change of the report |
| Part 4 of a report lists every place of the weather. With AORC on Chiwawa these are 865 rows, half of the page. A map and the lowest, the middle and the highest number would do where there are many | the next change of the report |
| What wader says of the input of EF5. It has three rules for it at `ca3fdf2`, for the directions of the water, the files of the weather and the parameters, and the report takes its answer about DHSVM alone. Asked by hand, the three have nothing against any input of T20's cases, and they find 7 of the 21 mistakes that T20 made on purpose (`docs/audit/ef5_snow_2026_12_29.md`). The build finds all 21, and the report repeats what the build found | more rules of wader for EF5, T21 |
| More than two runs in a row. Part 10 tells the run before a case. If that one began with a state too, the page names it and does not tell how to make it. It could go on from `build.yaml` to `build.yaml`, but where an output was moved since, nobody knows any more in which folder an older configuration lay, and the page would get longer with each run (fourth review) | somebody who passes on a case after three runs or more |
| The commit of wader. Its answer does not have it, so the page compares the numbers of the rules. Two versions can have the same numbers and look at other things: between `9145b52` and `f244d3b` wader had the same 38 numbers and six forms of the code for DHSVM (fourth review) | wader, if it writes its commit into `--json` |
| A folder of a case that is called like the user, such as `first`. The page takes the name for the user's and prints `../~/out/dhsvm/output`. Nothing tells the two apart. What part 10 tells somebody to do holds there too: it says that the place of the state has to be written into the configuration (fourth review). A path in the words of the user gets the same `~`: with a home folder called `camp_branch_aorc` the report of that case names its own folder as `~/camp_branch_again/t19/~/pyflwdir/second` | nothing yet |
| A path from the root of a disk right behind a Chinese letter, as in `数据来自/srv/x/dem.tif`. The page has all of it, for in `数据/x/dem.tif` nothing tells whether it begins with the `/` or with the folder `数据`. With a space or a colon before it, it is cut like any other, and so is one that goes through the folder of a person or begins with the name of a machine (found after the fifth review). For the same reason a relative path is cut where it goes through `home`, `Users`, `media`, `mnt` or `Volumes` right behind such a letter: `数据/media/2016/dem.tif` is `数据…/dem.tif` on the page, in the configuration at its end too, `数据/home/dem.tif` is `数据~`, and `~anna/张三/home/x.tif` is `…/张三~` (second look at #86). Behind another path and a mark such as `，` such a path takes the words before it along: `高程：/srv/x/dem.tif，土壤来自/lab/y/soil.tif` is `高程：…/soil.tif`. Where the configuration names a file in `/lab/y`, both are there (review of #89) | the user guide, T24: a space before a path |
| A path right behind a word or a number without a space, as in `from/srv/x/a.tif` or `图1/home/bob/a.tif`. The page has all of it, for it looks like a relative path that begins with the folder `from`. Only a folder of a person that the configuration names is cut there. `../../home/bob/x.tif` stays as well if the configuration does not name it, though it leads to the root of the disk. The other way round `-given/raw/dem.tif`, in a list without a space, is `-given…/dem.tif`, because `-given` looks like an option of a program (review of #89) | the user guide, T24: a space before a path |
| A name that only looks like a folder that is known. With `/data/x/a.tif` in the configuration the page has `… y/z/dem.tif` for `/data/x y/z/dem.tif`, and so the folder `z` (found after the fifth review). A mark such as `，` in the place of the space does the same. With `/data/dem.tif` it has `…/数据…，很大` for `/srv/x/数据/data，很大`, and so the folder `数据` (second look at #86) | nothing yet |
| A folder with an apostrophe, a comma, a semicolon or a square bracket in its name, or with more than three words, in a path that the configuration does not name. `/lab/O'Brien/x/dem.tif` is `…/O'Brien/x/dem.tif` on the page, for in a message such a sign stands behind a path more often than in one. Where the configuration names a file in that folder, the folder is known and is cut (second look at #86) | nothing yet |

**From the review of the user guide (T24)**, of 2026-12-31:

| point | needed for |
|---|---|
| The report takes the rounding out of two of DHSVM's sums, that of the water in the basin and that of the precipitation. The sums of what evaporates and of what runs into the channels are made in the same way, and no file has them for each cell, so nobody can say how far they are off. With all of them in double precision the mass error of DHSVM was within 0.002 mm of what the report leaves, in the six cases that were tried, in a year with 781,043 cells the report leaves 0.012 mm in all, and with 2,169,146 cells the two sums were off by 0.009 mm at most (`docs/audit/mass_error_2026_12_31.md`). And water that is lost is seen above the limit only, 0.1% of the precipitation or 0.5 mm | a basin of many millions of cells; a DHSVM that adds up in another order |
| How far DHSVM's sum of the precipitation can be off for its rounding. The report takes n x 2^-25 of it for the most, and that is so for rain that is the same in all cells. DHSVM adds up from the north to the south. Where much more falls in the north, the sum is large early and can be off by up to twice as much. In one hour with 55.9 mm on the northern 38% of the 781,043 cells of Cane Creek and 2.9 mm on the others DHSVM has 22.45 mm for 23.10 mm, 0.65 mm off where the report takes 0.54 mm for the most. So the check of the precipitation is not passed and that of the mass error is not done, though nothing is wrong. Lost water is not hidden by it: where the sum is off by more than the 0.1% that are allowed, the precipitation is not passed in any case. Of 6,000 such hours made at random 32 were beyond that number, and none of 5,394 other storms, 600 of them of two to six hours that differ (review of #102); of 3,000 more 20 were, by half as much again at most (by hand). The amounts of all cells, which `rain.py` has, would give a limit that always holds: 2^-24 of the sum after each cell, all of these added up and divided by the number of cells. It is 0.83 mm in that hour (by hand) | a storm of an hour, or of hours that are alike, on hundreds of thousands of cells |
| Other precipitation that differs from that of the case by less than its rounding can make passes for a rounding. In the even storm of 100.005 mm on 781,043 cells that is 2.33 mm. With 0.6 mm more in the file of the weather the mass error was not passed: this run makes water, "or more came in than the case has". With 0.6 mm more and as much lost both checks were passed (review of #102, and run again). In both the first page says in another line that a file of the input was changed, and does not pass that. The report could ask the checksums of the build before it takes a difference for a rounding. But they do not tell other rain from another temperature, which stands in the same file | runs with other weather than that of the build |
| The build does not see that a DEM is in feet, because it stops only at values below -500 and above 9,000 (`terrain.py`). With the DEM of Cane Creek in feet the terrain goes through without a word, and every slope of a channel is 3.28 times too steep (run). A key such as `dem.unit` could ask for the unit. The quick start says that it has to be meters | a DEM from a state or a county |
| A channel cannot end in a hollow of the land. The network comes from the filled DEM, so it crosses a sinkhole, a quarry or a lake without an outlet and goes on behind it, and DHSVM lets the water that comes to it there leave the basin. `lower_dem.py --leave` keeps the DEM of such a place, but not all of its water: in 24 basins of karst, dunes, lakes, potholes and quarries, 145 of 184 hollows deeper than 5 m have a channel, and the water of 48% of the cells that drain to them stays (run). A key could name the places where channels end. The quick start says that there is no way yet. It names the file with the channels, because the map in the report has no coordinates and does not mark the places where water stays | a basin with closed hollows |
| What the size of a cell does to the flow. With the same weather and the same values 392 mm went into the channels of Cane Creek with cells of 10 m and 310 mm with cells of 30 m, in the water year 2020 and from a cold start each. As much evaporated, and the soil kept less of the water (run). The finer DEM is steeper, 0.072 in the mean for 0.061, which lets water run faster through the soil. Whether that is the whole reason, and how much of it is left in later years, is open. The quick start names the two numbers | a choice of the grid for a study, and a calibration that is taken from one grid to another |
| The same with one map for both sizes. Since T26 the DEMs of 10 m and of 30 m come from the map of 1/3 arc-second, and 392 and 311 mm went into the channels, the numbers that the quick start has now. So the map is not the reason (`docs/audit/dem_2026_12_31.md`) | as above |
| How the elevations are brought to larger cells. The package takes a mean in which the middle of a cell counts most, and a mean makes slopes gentler: on the Chiwawa, with cells of 90 m, 0.424 in the mean, where single points of the same map have 0.439 and PNNL's own DEM 0.437. With `Gradient = TOPOGRAPHY` DHSVM moves the water in the soil by that slope. In the first four months after a cold start the outlet has 9.8% less water than with PNNL's DEM, and with single points 0.1% less. On Cane Creek, with cells of 30 m, single points give 4.1% more water in the first year than the mean, but the water of more cells stays on the ground, 3.13% for 1.40 (run). Which of them is nearer to a real basin is open, and a key could choose (`docs/audit/dem_2026_12_31.md`) | a calibration, and a comparison of two DEMs |
| A step between two tiles of 3DEP is told and not mended (section 2.10). What it does to a channel was seen in one basin, Cane Creek, where the tiles are 0.16 m apart in the median and the network is like that of the DEM from before. One pair of 150 is 24.7 m apart, and there a channel can follow the step. Nothing here tells which of the two tiles is right (`docs/audit/dem_2026_12_31.md`) | a basin where two surveys meet |
| A DEM of 3DEP that was repaired is a file of the user for the case. `lower_dem.py` prints the tiles and their days for its `version`, but the ETags are lost, and the report has no line on how far two tiles are apart, up to 1.25 m on Cane Creek. A key for a raster that is taken off the map, such as the one that the program writes beside the new DEM, would keep both (review of #99) | a repaired DEM where two surveys meet |
| `dem.as_of` goes by the day in the name of a file, and USGS puts files into the bucket days to months later. If one comes with a day before `as_of`, a computer that has no map in its cache gets another one than before. The ETags in the manifests of the two cases show it. With the day that the build names this is rare, at most 0.7% of the maps with four tiles in the worst of 34 months; with the day of the build itself it is up to 8.3% (review). The time at which the bucket got a file is no help, because a file that is put there again gets a new one: 1,153 of 4,837 have 2022-12-03. A key with the day of each tile would do, and the case has these days (`docs/audit/dem_2026_12_31.md`) | the same case on another computer, years later |
| What newer compilers need for DHSVM and EF5 belongs in the two scripts of wader, as `CFLAGS="${CFLAGS:-} -std=gnu17 -fpermissive"` and the like, so that a setting of the user stays. Then the two lines with `export` can leave the quick start, and the commit of wader that it names moves | the next change of these scripts |

**From the constant drop test (T27)**, of 2026-12-31:

| point | needed for |
|---|---|
| The example lets a channel begin at 0.05 km2, chosen by eye for Camp Branch. The constant drop test refuses that in 45 of 62 basins, but what comes out of it does not follow the streams that are mapped. In hills and mountains 0.05 km2 gives 1.7 times as many km of channel as are mapped, in the median of 24 basins, and field surveys find more streams than the maps have (reported). So the default stays. In dunes, on karst and between lakes it draws channels where there is no stream, as any area does. What the area is worth for the flow is open: issue #96 has first runs, one year on two basins (`docs/audit/constant_drop_2026_12_31.md`) | a default that goes by the land; T28 |
| The report could hold the channels of a case in the United States against the National Hydrography Dataset itself: the km for each km2, and how much of the mapped streams has no channel near. `t27_mapped_streams.py` does that for the record | T28 |
| With GRASS the report suggests no area. GRASS spreads what a cell drains over several lower ones and begins a channel by that count, which the case does not keep. The area along the flow directions is no stand-in: on Chiwawa the channels that GRASS draws pass from 0.3 km2 on, and those by that area from 0.5. The case could keep the count, as `accumulation` beside `drainage_area` | a suggestion for a case with GRASS |

**From NLDAS-2 (T29)**, of 2027-01-01, all in `docs/audit/nldas2_2027_01_01.md`:

| point | needed for |
|---|---|
| `temperature_lapse_rate` is 6.5 K/km in the example, and not that of the place. Around the three basins the stations show 3.6 to 5.9 K/km, and around the Chiwawa 2.8 K/km at the most on the wet days of winter. It matters most with NLDAS-2, where a basin can lie hundreds of meters off the height of its numbers: for 500 m and 2 K/km that is 1 K. The build says how far off the basin is. It could fetch the public stations around it, and say what they show | a snow basin with NLDAS-2 |
| The longwave stays as it is at the height of the cell, in every form of `forcing`. In NLDAS-2 100 m are worth about 4 W/m2. The reference evapotranspiration of EF5 is made for that height too | a basin far off the height of its weather |
| The longwave of AORC is that of NLDAS-2 and stands still for three hours too, but an hour of the case has the mean of its two ends. So every third hour has a part of the next three: 7 to 11 W/m2 off in the mean at four places in summer, and nothing in the mean of all hours. To take the start, as with NLDAS-2, changes every case with AORC | the next change of the files of AORC cases |
| The rain of NLDAS-2 on the Chiwawa is less than the river carries away, and the build says nothing of it, as with AORC | every mountain basin without a gauge |
| The rain of single hours. On the Chiwawa NLDAS-2 has 24.8 mm in one hour of a day on which AORC has no rain. Nothing in the build looks for such hours | the highest flows, floods |
| NLDAS-3 has cells of 1 km from 2001 on, and can be had without an account. It is a beta version, in files of about 13 GB for a day (looked up by hand) | once NASA calls it final |

T08 and T09 change the network and cut depth of Camp Branch and Arrowwood.
Results made with the earlier pipeline stay reproducible from the tag
`toolkit-2026.9.0`.
