# What terrain shading is worth on Chiwawa, 2026-12-30

DHSVM-PNNL `e6f333d`, PNNL's Chiwawa case, water year 1971. Script:
`scripts/acceptance/terrain_shading.py`, about 45 minutes; tables in
`terrain_shading_2026_12_30/`. Small streams, the map of the sky and Camp
Branch were added on 2026-12-31, after a review of #88, and the light of land
that leans to another side after one of #91. Camp Branch has a script of its
own, `scripts/acceptance/terrain_shading_camp_branch.py`, 8 minutes.

`casewright` is the name that Forktail had until January 1, 2027.

This package writes `Shading = FALSE`. Without terrain shading the year on
Chiwawa was said to have 7% more flow where both runs begin with PNNL's first
state (`input_set_2026_12_27.md`), and 4% more where each begins with the
state at the end of its own first year (`check_report_2026_12_29.md`). A
review of the reports on M2, M3 and M4 found that both numbers rest on two
faults of PNNL's example: it reads its weather three hours late, and its first
state holds old snow. The runs were made again here, first with a program
written for that alone (by hand) and then with the script above. They agree
with the review and show one thing more:

- With both faults put right the year has 1% less flow without the shading,
  not more. May has 23% more, and the highest 1% of the steps 39% more.
- Nearly all of that change in May and in the peaks is not the slope, the
  aspect or the shadows. It is light that gets lost in PNNL's maps, a tenth of
  what falls on the basin. With maps that keep it, May has 0.7% more without
  the shading, the highest 1% of the steps 3.9% more, and the year 0.6% less.
  Maps made without PNNL's programs give 0.2% more, 2.6% more and 0.3% less.
- That is the outlet. In small streams the season changes: of the 202 reaches
  that drain 1 to 10 km2, 28% have over 20% more or less flow in May without
  the shading, with maps that keep the light. Their year changes by 4% at
  most.
- On Camp Branch, 3.4 km2 that face southeast and have little snow, the year
  has 2% more flow without the shading. With the light of the same land turned
  to the north it has 3% less.

## What the switch turns off

More than the shadows. With `Shading = TRUE` DHSVM multiplies the direct
sunlight by a map for the month and the step of the day. In it the slope and
the aspect of the cell and the shadows of the ridges around it are one number
(source: `MakeLocalMetData.c:174-208`). With `FALSE` nothing else brings slope
and aspect into the sunlight: the function that could, `SolarAngle`
(`CalcSolar.c:254`), is called nowhere. Every cell then gets the sunlight of
flat, open ground. DHSVM's own name for the switch is terrain shading
(`data.h:246`), and here too it means slope, aspect and shadows.

The example also has a map of the part of the sky that a cell sees. It has no
effect. DHSVM has a line that multiplies the diffuse light by it
(`MakeLocalMetData.c:215`), but unless the weather comes from MM5 it reads the
map and then puts 1 in every cell (source: `InitMetMaps.c:73-86`). That is so
in the example and in every case of this package. The runs show it as well:
with this map and with 1 in every cell DHSVM writes ten files that are the
same, byte for byte. What it would do if DHSVM used it is below.

PNNL's repository has the programs that make the maps
(`DHSVM/program/make_shade_maps_bin.c`, `average_shadow_bin.c`,
`skyviewBin.c`). Run on the DEM of the example, for its centre, the meridian
of its clock and the 15th of each month, they give its 12 maps and that of the
sky again, byte for byte. So it is known what is in these maps, and that they
belong to the hours of the model's clock.

## The runs

Three things of the example change, and no other:

| | as in the example | put right |
|---|---|---|
| clock | `late`: its stamps mark the end of three hours and DHSVM takes them for the start (`forcing_2026_12_27.md`) | `right`: every stamp three hours earlier |
| old snow | `yes`: 76.6 mm of water in the first state, as a mean of the basin (`end_to_end_2026_12_28.md`) | `no`: 0 for every number of the snow in it |
| maps | `pnnl`: `Shading = TRUE` with its maps | `none`: `Shading = FALSE`, as this package has it |

All eight ways ran the water year three times in a row, the second and third
time from the state at the end of the time before. Another 17 runs have other
sets of maps, see "Most of it is lost light", and five more a DHSVM that uses
the map of the sky. In all 46 DHSVM ended with status 0, with a record for each
of the 2,920 steps, no NaN, and a mass error of at most 0.10 mm (limit 1 mm).
Nine of them had been made for T18, too, and have the same water balance, to
the last digit that DHSVM prints (`runs.csv`).

## What it is worth with PNNL's maps

The run without the maps against the one with PNNL's maps that is like it in
all else, at the outlet, without the first five days, second year, so each
from its own state (`flow_change.csv`):

| clock | old snow | year | November to March | day of low flow | highest 1% of the steps | daily NSE |
|---|---|---|---|---|---|---|
| late | yes | +3.8% | -12.9% | -19.4% | +28.7% | 0.784 |
| late | no | +2.3% | -14.3% | -19.7% | +28.7% | 0.775 |
| right | yes | -0.5% | -3.0% | -2.3% | +38.5% | 0.901 |
| **right** | **no** | **-1.0%** | **-3.2%** | **-2.2%** | **+38.5%** | **0.900** |

- *The year hardly changes.* The first year gives +6.9, +3.5, +1.6 and -0.6%
  in the same order, the third +2.9, +2.3, -1.1 and -1.1%. The 7 and the 4% of
  the older records are the first and the second year of the first row.
- *The season and the peaks change.* With both faults put right April has 29%
  more flow, May 23% more, June 17% less, July 39% less and August 36% less
  (`flow_change_monthly.csv`). The snow melts sooner: at the end of May 292 mm
  of water are left in it, in place of 452 (`months.csv`).
- *Inside the basin it is the same.* At the three reaches of 259, 113 and
  30 km2 the year has 1.0, 0.4 and 0.9% less, the highest 1% of the steps 18
  to 23% more, and the daily NSE is 0.87 to 0.89. With both faults left in,
  the year there has 2 to 14% more, and the NSE is 0.07 to 0.55.

## Why the year hardly changes

The second year of four of the runs, mm over the basin (`runs.csv`):

| | right clock, no old snow: with the maps | without | the example as it is: with the maps | without |
|---|---|---|---|---|
| precipitation | 1,575.7 | 1,575.7 | 1,575.7 | 1,575.7 |
| evapotranspiration | 196.9 | 216.0 | 177.6 | 207.1 |
| from the snow to the air | 9.1 | 9.5 | 9.3 | 8.5 |
| to the channels | 1,362.3 | 1,347.4 | 1,328.1 | 1,376.9 |
| more in the basin at the end than at the start | 7.4 | 2.8 | 60.7 | -16.9 |
| snow at the start, at the end | 10.3, 14.8 | 4.9, 4.9 | 138.0, 195.5 | 36.9, 18.9 |
| sunlight on the basin, W/m2 | 190.8 | 212.8 | 192.0 | 201.5 |

- Without the maps there is more sunlight, and 19.1 mm more evaporates. With
  both faults put right the channels lack most of that: they get 14.9 mm less.
- In the example as it is even 29.5 mm more evaporates, and still the channels
  get 48.8 mm more. That is snow. The run with the maps ends the year with
  57.5 mm more of it than it began with, and the one without them with 18.0 mm
  less. So the 4% is water of other years.

**The old snow.** With the late clock and the maps the snow that outlasts the
summer grows from year to year: 76.6 mm in PNNL's first state, then 138.0,
195.5 and 253.1 mm. With the right clock it shrinks, to 67.2, 62.0 and
60.3 mm. Without the maps it is 36.9, 18.9 and 11.5 mm with the late clock and
30.7, 13.3 and 7.7 mm with the right one.

## Most of it is lost light

PNNL's maps give the light on a square metre of the slope. The program that
makes them takes the cosine of the angle between the sun and the slope and
does not divide it by the cosine of the slope (source:
`make_shade_maps_bin.c:613`). DHSVM multiplies the light on flat ground by it
(`MakeLocalMetData.c:208`), and the comment above that line has the same
formula. But the rest of DHSVM counts by the area of the cell on the map. The
light on a square metre becomes a depth of melt (`SnowMelt.c:186`), and that is
added to the rain of the cell as it is (`MassEnergyBalance.c:467-488`); the
slope of a cell enters the flow of water only. A slope has more square metres
than the map, 11% more in the mean of this basin. So each cell gets too
little, by the cosine of its slope, 0.91 in the mean.

What misses one slope falls on another, so the basin as a whole should get
about what falls on flat ground. Computed by hand for every hour of May 15 and
weighted by the height of the sun, 0.91 of the direct light is left when it is
taken for a square metre of the slope, and 1.00 when it is taken for one of
the map. On January 15 it is 0.98 and 1.09, because the basin as a whole is
tilted to the south, by 2 degrees.

PNNL's programs make other maps when some words in them are changed (`CHANGES`
in the script), and one set is made without them (`own`). With the right clock
and no old snow, the run without maps against the one with each set, at the
outlet, second year (`flow_change.csv`, `flow_change_monthly.csv`,
`runs.csv`):

| maps | what they hold | sunlight on the basin, W/m2 | year | November to March | May | highest 1% of the steps | daily NSE | snow at the end of May, mm |
|---|---|---|---|---|---|---|---|---|
| `pnnl` | slope, aspect and shadows, as in the example | 190.8 | -1.0% | -3.2% | +22.7% | +38.5% | 0.900 | 452 |
| `mended` | the same, two faults put right (next section) | 192.0 | -1.3% | -5.3% | +20.6% | +36.7% | 0.912 | 443 |
| `mended_area` | and for a square metre of the map | 207.5 | -0.9% | -3.3% | +4.1% | +10.0% | 0.993 | 335 |
| **`mended_all`** | **and to the nearest whole number** | **212.9** | **-0.6%** | **-2.4%** | **+0.7%** | **+3.9%** | **0.998** | **306** |
| `own` | slope, aspect and shadows, made without PNNL's programs | 215.8 | -0.3% | -1.9% | +0.2% | +2.6% | 0.997 | 297 |
| `dim` | flat ground, no ridge, 9% less direct light everywhere | 194.0 | -1.2% | -1.5% | +13.8% | +26.3% | 0.940 | 400 |
| `flat` | flat ground, no ridge | 208.9 | -0.2% | 0.0% | +2.2% | +3.9% | 0.998 | 312 |
| `slope` | slope and aspect | 194.9 | -0.7% | -3.8% | +20.1% | +35.5% | 0.921 | 428 |
| `ridges` | shadows | 190.2 | -1.6% | +2.0% | +17.1% | +30.9% | 0.927 | 423 |
| none | | 212.8 | | | | | | 292 |

- *With maps that keep the light little is left* (`mended_all`). The basin
  gets the sunlight of flat ground again, and at the outlet the flow is nearly
  the one without maps. At the three reaches inside, the year has 0.3 to 0.7%
  less without them and the highest 1% of the steps 2.7 to 4.5% more. The
  smallest reach differs most: 9.7% less from November to March, 5.1% less in
  May.
- *April is the month that is least sure.* It has 3 to 4% of the year's flow,
  and the melt begins in it. Without the maps the outlet has 8.2% more then,
  and the reaches of 259 and 113 km2 have 29.6 and 23.4% more. With `own` it is
  2.5% less, 9.3% more and 2.8% more.
- *Maps that owe nothing to PNNL's programs say the same* (`own`). The script
  makes them from the DEM (`own_maps`): the direct light on a square metre of
  the map, summed over the three hours of a step, divided by the same sum for
  flat ground. In the 37 steps of 96 in which the sun is up all the time the
  mean of the basin is within 0.02 of that of `mended_all` (by hand). At
  sunrise and sunset it is higher, 1.21 in place of 0.74 from 06 to 09 h in
  January, for dark hours take nothing away (`light.csv`). Inside the basin the
  year has at most 0.5% less without maps, the highest 1% of the steps 1.5 to
  3.1% more, and the smallest reach 7.7% less from November to March.
- *Without maps DHSVM is nearer to that than with PNNL's.* Against `mended_all`
  the daily flow has an efficiency of 0.998 without maps and of 0.931 with
  PNNL's, and at the smallest reach of 0.984 and 0.869
  (`against_mended_all.csv`).
- *The other way round it is the same.* 9% less direct light everywhere, with
  no slope and no shadow in the maps (`dim`), does about two thirds of what
  `mended` does: 14 of its 21% in May and 26 of its 37% in the highest 1% of
  the steps.
- *`slope` and `ridges` do not tell how much belongs to either.* Each alone
  takes about as much light from the basin as both together, and changes the
  flow about as much.
- *The decimals are light, too.* The maps hold whole numbers, 22 for flat
  ground. Both programs cut the decimals off, the first for every hour and the
  second for the mean of three. For clear days over the year `mended_area`
  leaves the basin 0.96 of the direct light of flat ground, `mended_all` 0.99
  and `pnnl` 0.88 (by hand).
- *What `flat` does comes mostly from the hours.* A map is the mean of three
  hourly ones. At sunrise and sunset one or two of them are dark, though the
  sunlight in the tables is a mean with the dark hours in it already.
  `mended_all` has this in it, too, and `own` has not.

## In small streams the season changes

The reaches above drain 30 km2 or more. The second year without maps was
compared at each of the 494 reaches of the example as well, right clock, no
old snow (`reaches.csv`; by size, `reaches_in_short.csv`, counted from the
rounded numbers of the first). The first number is against `mended_all`, the
one in brackets against `own`:

| land above the lower end | reaches | over 20% more in May | over 20% less in May | daily NSE below 0.9 | year, all reaches |
|---|---|---|---|---|---|
| less than 1 km2 | 163 | 26 (26) | 36 (41) | 93 (104) | -4.8 to +4.4% (-4.7 to +4.3%) |
| **1 to 10 km2** | **202** | **29 (35)** | **27 (32)** | **66 (87)** | **-4.0 to +3.8% (-3.9 to +3.8%)** |
| 10 to 30 km2 | 51 | 0 (2) | 0 (0) | 9 (11) | -2.2 to +1.7% (-2.0 to +1.9%) |
| 30 to 100 km2 | 30 | 0 (0) | 0 (0) | 0 (0) | -1.5 to +0.5% (-1.3 to +0.8%) |
| 100 km2 or more | 48 | 0 (0) | 0 (0) | 0 (0) | -0.8 to -0.6% (-0.6 to -0.3%) |

- *From 1 to 10 km2 the change in May is over 20% at 28% of the reaches*, and
  at 33% with `own`. The daily NSE is below 0.9 at 33 and 43% of them.
- *It follows the light.* Take the quarter of these reaches with the least
  light in May. Without the maps they get more, their snow melts sooner, and
  the median of them has 18% more flow in that month (22% with `own`). In the
  quarter with the most light it has 17% less (24%).
- *Downstream the two cancel out.* From 30 km2 on no reach has a change of 20%
  in May.
- *The year changes little*, by 4% at most from 1 to 10 km2 and by 5% below
  1 km2.

## The map of the sky

DHSVM reads this map and does not use it (above). To see what it would do,
DHSVM was built once more with one thing changed: it keeps the map (`KEPT` in
the script). With 1 in every cell of the map this build writes the same ten
files as the one it was made from. Right clock, no old snow, second year; the
run without maps against the one with them, at the outlet:

| maps | map of the sky | sunlight on the basin, W/m2 | year | November to March | May | highest 1% of the steps | daily NSE | snow at the end of May, mm |
|---|---|---|---|---|---|---|---|---|
| `mended_all` | not used | 212.9 | -0.6% | -2.4% | +0.7% | +3.9% | 0.998 | 306 |
| `mended_all_sky` | that of the example | 208.6 | -0.8% | -1.4% | +3.0% | +7.5% | 0.996 | 327 |
| `own` | not used | 215.8 | -0.3% | -1.9% | +0.2% | +2.6% | 0.997 | 297 |
| `own_sky` | made without PNNL's programs | 215.4 | -0.4% | -1.5% | +0.3% | +2.8% | 0.998 | 299 |

- *The example's map loses light, too*, and for the same reason: it is for a
  square metre of the slope. In the mean of the basin it is 0.90
  (`light.csv`), and 1.00 when each cell is divided by the cosine of its slope
  (by hand).
- *One for a square metre of the map changes next to nothing.* It is the light
  of a sky that is equally bright everywhere (`own_maps`), 0.99 in the mean of
  the basin.

## Two faults in the program that makes the maps

In `make_shade_maps_bin.c` (source, run):

- *Slopes that face west are turned.* The aspect comes in radians, from -pi to
  pi. To make a negative one positive the program adds 57.29578, the degrees
  of a radian, and not 2 pi (line 588). That turns it by 43 degrees: a slope
  that faces southwest is taken for one that faces west.
- *Ridges far away are missed.* The program looks for a ridge as far as the
  height above the cell times the tangent of the sun's altitude (line 641).
  The shadow is as long as the height divided by it. With the sun 10 degrees
  above the horizon the search ends after 3% of the way.

The light on every cell was computed once more for this record, from vectors
and with a walk to the edge of the grid (by hand, for each hour of January 15
and May 15). Within one of the 255 steps of the map this agrees with the
mended programs, for a square metre of the slope and for one of the map, in all
but 11 of 55,034 cells at every hour, and with the program as it is in 50 to
82% of them. In January PNNL's maps give the basin 1.47 and 1.93 times the
direct light of flat ground from 06 to 09 h and from 15 to 18 h, and those of
`mended` 0.68 and 0.63. Around noon it is 0.73 and 0.77 in place of 0.93 and
0.95 (`light.csv`).

For the flow these two matter little: `mended` is close to `pnnl` in the table
above.

## Camp Branch: 3.4 km2 and little snow

Everything above is Chiwawa, where snow makes the flow. Camp Branch in North
Carolina is a small, steep basin that faces southeast. As a whole it falls by
15.6 degrees, to 134 degrees from north: that is the mean of the slopes of its
cells, each with its direction, and the script prints it. The case is the
example of `casewright init` with the boundary, the DEM and the clock of the
basin, and all of it is public: the weather of AORC, the soil of SOLUS100, the
land cover of Annual NLCD for 2016, and the package's own values. What has no
default is as in the example, the soil depth of 2 to 6 m too. Two settings are
other ones, those of the other scripts for Camp Branch: a channel starts where
47,571.5 m2 drain, not 50,000, and the width and the bank height of the
channels follow the Appalachian Highlands, not the whole country.

DHSVM ran the water years 2017 to 2019 twice in a row, without maps and with
maps for each hour that are made as `own` is. The second time, without its
first five days, at the outlet, the run without the maps against the one with
them (`camp_branch.csv`, rows `own`):

| water year | year | November to March | day of low flow | highest 1% of the hours | daily NSE | sunlight without and with, W/m2 | evapotranspiration without and with, mm |
|---|---|---|---|---|---|---|---|
| 2017 | +2.1% | +4.9% | +6.7% | +1.4% | 0.998 | 190, 207 | 619, 626 |
| 2018 | +2.0% | +3.0% | +3.5% | +1.3% | 0.996 | 190, 206 | 661, 679 |
| 2019 | +2.1% | +2.2% | +4.4% | +1.6% | 0.998 | 193, 208 | 661, 687 |
| all three | +2.0% | +2.7% | +6.9% | +1.4% | 0.998 | 191, 207 | 1,941, 1,992 |

- *There is more flow, because less evaporates.* With the maps the basin gets
  8% more sunlight than flat ground would, for it leans towards the sun.
  Without them that is missing. In the three years 51 mm less evaporate, and
  51 mm more come to the channels.
- *Most of the difference comes from August to October*, 9 of the 17 mm in a
  year (`camp_branch_months.csv`). The sun is lower by then, and the trees
  still have their leaves. In winter the maps add more to the direct light,
  1.36 times that of flat ground in January and 1.40 times in December against
  1.00 in June, but then little evaporates. The flow shows it later. At the end
  of September the soil holds 3.5 to 8.0 mm more without the maps (by hand).
  October then has 5% more flow, November 7%, and March to August about 1%.
- *Snow has little part in it.* At its most it holds 25 mm of water.
- *Inside the basin* the year has more flow at 37 of the 39 reaches, by up to
  6.3%, and less at two, by up to 2.2%. The daily NSE is 0.98 or more
  (`camp_branch_reaches.csv`).
- *Ridges far away change nothing here.* The DEM of the fixture ends 560 m
  beyond the basin. With maps from one that reaches 5 km farther, from the same
  tile, the light of each month is the same within 0.002 in the mean of the
  basin, and the changes of the flow in the table differ by less than 0.02
  percentage points (by hand).

### The same land with its light turned

The basin leans towards the sun, and that makes the sign. For one that leans
away from it, the light was made once more for the same land after a turn, so
that as a whole it falls to the south, the northeast and the north. Only the
light is another one. The DEM of DHSVM, the channels, the soil, the land cover
and the weather stay as they are, and so does the run without maps. All three
years, the second time, at the outlet, that run against the ones with maps:

| the basin falls to | direct light in January and December, 1 on flat ground | year, all three | each year | November to March | day of low flow | highest 1% of the hours | daily NSE | sunlight without and with, W/m2 | evapotranspiration without and with, mm |
|---|---|---|---|---|---|---|---|---|---|
| southeast, as it does | 1.36, 1.40 | +2.0% | +2.0 to +2.1% | +2.7% | +6.9% | +1.4% | 0.998 | 191, 207 | 1,941, 1,992 |
| south | 1.53, 1.58 | +2.7% | +2.5 to +3.2% | +3.9% | +9.4% | +2.2% | 0.997 | 191, 212 | 1,941, 2,009 |
| northeast | 0.66, 0.63 | -2.2% | -3.5 to -1.7% | -2.7% | -8.0% | -1.3% | 0.998 | 191, 176 | 1,941, 1,883 |
| north | 0.47, 0.42 | -3.3% | -4.9 to -2.8% | -4.1% | -12.5% | -2.1% | 0.995 | 191, 168 | 1,941, 1,852 |

- *Away from the sun it is less flow, not more.* On land that falls to the
  north the maps take 12% from the sunlight of flat ground. Without them the
  basin has it, 89 mm more evaporate in the three years, and 87 mm less come to
  the channels.
- *The size stays the same*, 2 to 3% in the three years together. The most in
  one year is 4.9%, to the north in 2017, the driest of the three. The daily
  NSE is 0.987 or more in every year.
- *Inside the basin* the year has less flow at 35 of the 39 reaches where it
  falls to the north, by up to 6.4%, and more at four, by up to 2.6%.
- *Ridges far away change little here, too.* With the DEM that reaches 5 km
  farther the light of a month is less by up to 0.005 to the north and by up to
  0.011 to the northeast and to the south, in the mean of the basin. The
  changes of the flow in the table then differ by at most 0.06 percentage
  points, those of the day of low flow by up to 0.3 (by hand).
- *The turn is right.* After 90, 180 and 270 degrees the maps are those of a
  DEM that was itself turned, cell for cell (by hand).

## What maps of this package would need

Version 0.1 has none. If a later one makes them, for `Shading = TRUE`:

- the light for a square metre of the map, the light of three hours on the
  slope divided by that on flat ground, and the nearest whole number;
- the aspect from 0 to 2 pi and the whole length of a shadow;
- the hours of the clock with which DHSVM reads the weather;
- no map of the sky, as long as DHSVM puts 1 in it. A map for a DHSVM that
  uses it has to be for a square metre of the map as well.

`own_maps` in the script does all of this.

## What this does not show

- Two model runs against each other, on Chiwawa for one water year. T23 (pull
  request 87) has such runs for the water years 1992 to 2013 and sets them
  beside a gauge. There the flow without the shading is 0.6% less than with the
  maps put right, 0.1% less in May and 2.6% more on the highest 1% of the days.
- What a user of this package gets on Chiwawa: every number of Chiwawa above is
  of PNNL's soil and vegetation. T23 has runs with the default values, too
  (`chiwawa_gauge_2026_12_30.md`). Beside maps made as `own` is, the year there
  has 0.8% less flow without the shading with PNNL's weather (1992 to 2013) and
  0.1% less with AORC (1998 to 2003), and May 6.8 and 4.2% less. Beside PNNL's
  maps put right it is 1.4 and 0.3%, and 7.1 and 4.5% in May.
- Small streams in other years. Their numbers are those of 1971.
- A real basin that faces north. For Camp Branch only the light was turned.
  Its trees, its soil and its snow stay those of a slope to the southeast.
- The maps are those of the 15th of each month. The sun of DHSVM is up to 33
  minutes off (`input_set_2026_12_27.md`), and that of the program is off in
  the same way. That of `own` is on time.
- What the map of the sky would do in small streams.
- Light that one slope throws on another is in neither.
- PNNL's channel network is on both sides on Chiwawa.
