# What terrain shading is worth on Chiwawa, 2026-12-30

DHSVM-PNNL `e6f333d`, PNNL's Chiwawa case, water year 1971. Script:
`scripts/acceptance/terrain_shading.py`, about 40 minutes; tables in
`terrain_shading_2026_12_30/`.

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
same, byte for byte.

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
sets of maps, see "Most of it is lost light". In all 41 DHSVM ended with
status 0, with a record for each of the 2,920 steps, no NaN, and a mass error
of at most 0.10 mm (limit 1 mm). Nine of them had been made for T18, too, and
have the same water balance, to the last digit that DHSVM prints (`runs.csv`).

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
(`MakeLocalMetData.c:208`) and counts light, snow and water by the area of the
cell on the map (`MassEnergyBalance.c:467-488`); the slope of a cell enters
the flow of water only. But a slope has more square metres than the map, 11%
more in the mean of this basin. So each cell gets too little, by the cosine of
its slope, 0.91 in the mean.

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

## What maps of this package would need

Version 0.1 has none. If a later one makes them, for `Shading = TRUE`:

- the light for a square metre of the map, the light of three hours on the
  slope divided by that on flat ground, and the nearest whole number;
- the aspect from 0 to 2 pi and the whole length of a shadow;
- the hours of the clock with which DHSVM reads the weather;
- no map of the sky, as long as DHSVM puts 1 in it.

`own_maps` in the script does all of this.

## What this does not show

- One water year, one basin, and two model runs against each other. T23 (pull
  request 87) has such runs for the water years 1992 to 2013 and sets them
  beside a gauge. There the flow without the shading is 0.6% less than with the
  maps put right, 0.1% less in May and 2.6% more on the highest 1% of the days.
- The maps are those of the 15th of each month. The sun of DHSVM is up to 33
  minutes off (`input_set_2026_12_27.md`), and that of the program is off in
  the same way. That of `own` is on time.
- What the map of the sky would do if DHSVM used it. That was not run.
- Light that one slope throws on another is in neither.
- PNNL's channel network is on both sides.
