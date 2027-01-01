# The input of EF5/CREST (T20), 2026-12-28

EF5 `chrimerss/EF5@ac5b513`, DHSVM-PNNL `e6f333d`, pyflwdir 0.6.0, GRASS
8.3.2. Scripts in `scripts/acceptance/`: `t20_ef5.py` with `crest_again.py`,
`t20_rules_of_ef5.py` and `t20_against_dhsvm.py`; tables in
`ef5_input_set_2026_12_28/`. Issue #74, confirmed by the maintainer on
2026-12-28. The design is in PLAN.md 2.11.

`casewright` is the name that Forktail had until January 1, 2027.

T10 gave EF5 the terrain and a uniform rain. Here `casewright build` writes
all that EF5 needs to run CREST with kinematic wave routing: a grid of
precipitation and one of evapotranspiration for every step, the parameters and
the control file. It takes them from the standard case that DHSVM gets as
well. So far there is no snow; EF5's Snow-17 and Chiwawa follow.

The basin is Camp Branch, the time the water year 2017 in 8,760 steps of an
hour. The case is built from the boundary and the DEM on, with the weather of
AORC, the soil of SOLUS100 and the vegetation of Annual NLCD, which are all
public. It is built three times. `pyflwdir` and `grass`, one for each routing
engine, have the parameters that are derived from the case. With these all
runoff goes into the interflow. `given` has numbers and rasters as a user may
have them, among them one of paved ground, so that water runs over the ground
as well.

A second program, `crest_again.py`, reads the files of the case and computes
what EF5 should make of them. It uses nothing of this package. Its equations
are those of CREST in EF5's source, the report of ASCE and Darcy's law.

## The limits of issue #74: accepted

The numbers are those of the criteria in the issue (`cases.csv`,
`forcing.csv`, `balance.csv`).

| | limit | pyflwdir | GRASS | given |
|---|---|---|---|---|
| 1. cells that EF5 walks, of those in the basin | all | 4,276 of 4,276 | 4,297 of 4,297 | 4,276 of 4,276 |
| 1. errors, warnings and missing files in the log, and `missingQPE` | 0 | 0 | 0 | 0 |
| 1. rows in the table of the outlet | 8,760 | 8,760 | 8,760 | 8,760 |
| 2. precipitation that EF5 writes out, the cell and hour that is furthest off, mm/h | 0.00001 | 0.000001 | 0.000001 | 0.000001 |
| 2. evapotranspiration, likewise | 0.00001 | 0 | 0 | 0 |
| 2. their means in the table, which has two decimals, mm/h | 0.006 | 0.0050 | 0.0050 | 0.0050 |
| 4. soil water, the hour that is furthest off, % of `wm` | 0.02 | 0.0051 | 0.0053 | 0.0051 |
| 4. fast and slow flow, likewise, 0.001 mm/s | 0.0005 | 0.00005 | 0.00005 | 0.00005 |
| 5. runoff that is neither in the outflow nor left in the basin, % | 0.1 | 0.0001 | 0.0002 | 0.0006 |
| 6. channel cells of EF5, and of the network | the same | 284, the same | 244, the same | 284, the same |
| 8. discharge of a run in two halves, as printed | the same | at all 39 gauges | at all 25 | at all 39 |
| 9. files that differ in a second build, but for the time of writing | 0 | 0 of 17,536 | 0 of 17,536 | 0 of 17,531 |
| 10. interflow at the end, the cell that is furthest off, % | 0.5 | 0.28 | 0.28 | 0.0002 |

3. In a station file on a clock five hours behind UTC, 7.2 mm of rain fall in
one hour. EF5 has them from 18:00 to 19:00 UTC, where they belong, and with
steps of three hours from 17:00 to 20:00, and in no other step
(`hour_of_rain.csv`).

7. Fourteen mistakes made on purpose all stop before EF5 starts, and the
message names the file. They are listed below.

9. Since the check report (T19) a build leaves three files more: what it said,
the configuration that it read, and the checksums of the input. The first two
hold the name of the folder, which is another one for a second build. The
script compared them as they are at first and called them different. Now it
leaves the name out. Run again on 2026-12-30 with T19 in the code, all criteria
are met. Every other number in the tables that it writes is the same, and in
`mistakes.csv` the check says "1 step" now where it has "1 steps".

The folder was also moved to a path with a space in it. EF5 gives the same
tables there.

**Where the water of the year goes** (`balance.csv`):

| mm over the basin | pyflwdir | GRASS | given |
|---|---|---|---|
| precipitation | 1,187.4 | 1,187.4 | 1,187.4 |
| evapotranspiration of short grass, which EF5 gets | 863.1 | 863.1 | 863.1 |
| runoff over the ground | 0 | 0 | 251.6 |
| runoff into the interflow | 653.9 | 653.9 | 292.6 |
| flows out | 614.0 | 594.1 | 544.0 |
| left at the end as interflow | 39.8 | 59.7 | 0.1 |
| left on the ground and in the channels | 0.1 | 0.1 | 0.1 |

## The interflow, and two changes made after the comparison had been seen

**`leaki` and `under` got other values after the first comparison with DHSVM
had been seen, and criterion 10 was added after it too.** Issue #74 says the
same, and had the limit of criterion 10 before the first run that computes it.
The nine other criteria and their limits are as they were confirmed.

At first `leaki` was 1, and `under` alone had the speed of the interflow. The
nine criteria were met. But the highest 1% of EF5's hours were 2.6 times those
of DHSVM with pyflwdir and 3.4 times with GRASS. That was the reason to look
for a cause.

The cause is a rule of EF5: a cell that drains into a channel gives it the
share `leaki` of its interflow in every step, however small `under` is
(source: `KinematicRoute.cpp:310-341`, `541-592`; run: `rules.csv`). With 1
the cells beside a channel hold no interflow at all. They are 8.1% of the
basin with pyflwdir and 14.7% with GRASS, so the highest flows also depended
on the routing engine.

Now both come from Darcy's law. With the speed v = conductivity x slope /
(porosity - field capacity), the distance L to the next cell and the time step
dt, `leaki` is v dt / L, the share that this speed brings to the next cell in
a step, and `under` takes what leaves a cell just that far. Why this stands on
its own:

- **No flow goes into it,** DHSVM's or a measured one. It takes the
  conductivity, the slope, the soil depth, the porosity and the field capacity
  of the case, the size of the cells and the time step.
- **It makes one rule for all cells.** At a speed v the share v dt / L leaves
  a cell, whatever lies below it. That was so before in every cell but those
  beside a channel, and there it was 1.
- **It is tested by itself.** Criterion 10 compares the interflow in every
  cell with a program that knows Darcy's law and not `leaki`. (For `given`,
  where both are numbers of the user, that program follows EF5's rule.)
- **DHSVM does not speak for it.** With the weather of AORC the two models
  come closer to each other by it, with the station file and the calibrated
  soil of the present case they move apart:

| the outlet, EF5 against DHSVM | | all flow, % | November to March, % | low flow, % | highest 1% of hours, % | daily NSE |
|---|---|---|---|---|---|---|
| AORC, pyflwdir | before | +16.3 | +18.8 | -48 | +163 | 0.35 |
| | now | +16.1 | +13.6 | -17 | +46 | 0.62 |
| AORC, GRASS | before | +16.3 | +19.7 | -21 | +236 | 0.09 |
| | now | +15.7 | +13.5 | +16 | +29 | 0.63 |
| station file, pyflwdir | before | +17.4 | +4.1 | +81 | +9 | 0.69 |
| | now | +17.4 | -0.1 | +104 | -42 | 0.51 |
| station file, GRASS | before | +17.5 | +3.7 | +86 | +45 | 0.68 |
| | now | +17.1 | -1.0 | +130 | -47 | 0.48 |

`against_dhsvm_leaki_1.csv` has the comparison before the change, made with
the package at `e53c706` and the leaves that three forests have since
2026-12-29. With their old leaves the lines of AORC had 0.28 and -0.01 for the
NSE before the change, and 0.61 and 0.65 after it.

What is left of criterion 10, 0.28%, lies in the cells beside a channel. What
leaves a cell counts as 0.1% longer than a step on its way, because EF5 would
else take some of it a cell further, and all of it if that is a channel. The
share `leaki` is 0.1% higher for it, and beside a channel all of that arrives.
In all other cells the interflow is within 0.01%.

**The slope in that speed was changed too, after the review of the first
part** (pull request #75). It was the slope that EF5 has for itself: from
elevations cut to whole metres, and with 1 m for every drop that is less
(source: `BasicGrids.cpp:940-1076`). Darcy's law has no such limit, and EF5's
own slope does not matter here, for `under` is divided by the root of it and
EF5 multiplies with the same (source: `KinematicRoute.cpp:518-526`). So a
gentle hillside was too fast. From a plane with a slope of 1% and cells of 30 m
EF5 let 5.01% of the water out in 60 days, where Darcy's law gives 1.50%; with
the slope of the DEM it is 1.50% (run). The second program had not seen this,
because it had the same slope.

Now both take the drop to the next cell from the DEM. Where that cell is not
lower, on a flat or in a pit, they take the drop to the first cell on the way
of the water that is, over the length of that way. The way ends in the first
channel cell, at its bed, for from there on the water is in the river. (That
was added after the review of the second part. In this case no cell of a
hillside is level, and no number changed.) A least slope for all such cells
would be one more number to choose. Pan et al. (2004,
doi:10.1029/2004WR003069) compared the two for the topographic index of
hillsides of a known shape. Where the slopes are small this one was the more
accurate. They fill the pits of the DEM first and then look for a lower cell.
Here nothing is filled, so the way out of a pit is longer and its slope
smaller. No case had such a cell, and which slope is better was not tested.

On Camp Branch that is little. With pyflwdir every cell of the hillside falls
by 1 m or more. With GRASS 49 do not. For them the flow of the first year is
0.5% lower, and that of the second one, which is compared with DHSVM, 0.3%.
Criterion 10 now finds the slope of before: with it 48 of these cells and 97
below them are off by more than the limit, the furthest by 182%. Chiwawa has
more of them (`ef5_snow_2026_12_29.md`). All numbers of this record are from
after the change, but for those in the lines "before".

**What one speed cannot do.** EF5 has one speed for a cell, whatever is in its
store. The derived one takes the mean conductivity over the soil depth, so it
is that of a soil full of water. The conductivity falls with depth, and DHSVM
reckons with that: while its water table is deeper than `Depth Threshold`,
0.5 m here, the water moves at 43 to 47% of that speed with the soil of
SOLUS100, and at 20 to 23% with that of the present case (source:
`CalcTransmissivity.c:68-81`). What that is worth was tried by hand, with both
of these soils and both engines: with the slower speed EF5 has 0.4 to 2.5% less
flow over the whole time and 4 to 6% less in the highest 1% of the hours, but
62 to 174% more on days of low flow. The daily NSE against DHSVM falls to 0.44
and 0.39 with AORC, and to 0.27 and 0.26 with the station file. The full soil
was kept because it is what issue #74 has, not because of these numbers. Who
needs the low flow of EF5 has to calibrate `under` and `leaki`.

**The interflow store has no upper limit.** At the end of the year 42 cells
with pyflwdir and 114 with GRASS have more in it than their soil could hold, by
3.3 and 16.1 mm over the basin, of 39.8 and 59.7 mm. In DHSVM such water comes
to the surface (source: `UnsaturatedFlow.c:222-241`). `casewright build` now
counts beforehand where that may come to pass, here in 171 and 248 cells
(`the_build_says` in `balance.csv`). On Chiwawa it is 23% of the basin
(`ef5_snow_2026_12_29.md`).

**Two thirds of the highest flows come from the channel cells themselves.**
EF5 puts all interflow of a channel cell into the channel in the step in which
it forms, with `leaki` 0 too (`rules.csv`), and no parameter changes that.
These cells are 6.6% of the basin with pyflwdir and 5.7% with GRASS. Of the
interflow that comes into the channels in the year they give 7.0% and 6.2%, but
in the 1% of the hours in which most of it comes 67.8% and 64.5%
(`balance.csv`, from the second program; that of the review found the same). So
the highest flows of EF5 depend more on how many cells the channels take than
on the hillsides. That is to be kept in mind where they are held against those
of DHSVM. On Chiwawa, where snow melts for weeks, these cells give 14 and 17%
(`ef5_snow_2026_12_29.md`).

## What EF5 does with its parameters

Found in the source and seen on a valley of 132 cells, of which 12 are
channels and 24 drain into one (`t20_rules_of_ef5.py`, `rules.csv`):

| rule | source | run |
|---|---|---|
| A channel carries Q on the area `ALPHA` Q^`BETA`, and a hillside q at the depth `ALPHA0` q^0.6. The manual and Flamig et al. (2020) write Q = alpha A^beta | `KinematicRoute.cpp:277-300`, `348-406` | in steady rain the first gives 0.9998 of the water in the model, the second 0.14 |
| A cell that drains into a channel gives it the share `LEAKI` of its interflow in every step, however small `UNDER` is | `KinematicRoute.cpp:310-341`, `541-592` | with `UNDER` 1e-9, ten days after an hour of rain, 0.27 of it has left with `LEAKI` 1 and with 0.5: the 36 cells. With 0 it is 0.09: the 12 |
| Interflow whose way leads to no channel cell is lost at the outlet | the same | nothing has left, and nothing is in the store |
| `ISU` and the state `kwr_IR` hold mm divided by the seconds of a step | `KinematicRoute.cpp:310-314`, `440-442` | 0.01 is 36 mm with steps of an hour and 9 mm with steps of 15 minutes |
| A parameter is its number times its grid, and a 0 in the grid is read as 0.01 | `CRESTModel.cpp:313-327`, `KinematicRoute.cpp:449-465` | `WM` 1 with a grid of 100 gives the table of `WM` 100, and `IM` 1 with a grid of 0 that of 1% |
| `IM` is % as a number and a share as a grid | `CRESTModel.cpp:305-307` | `IM` 1 with a grid of 0.05 gives the table of `IM` 5 |
| A cell without a value takes the number that stands for no data | `CRESTModel.cpp:313-371` | `WM` without data in half of the basin: no message, 91% of the outflow |
| Of `UNIT` only the part after the slash counts | `Simulator.cpp:95-107` | `m/h` gives the table of `mm/h` |

## Mistakes

Ten wet days of `pyflwdir`, from 2017-04-01 on, 240 steps. Each mistake is
found before EF5 starts: `check_inputs`, which `casewright build` and `run_ef5`
both use, names the file. The table says what EF5 itself does with it, in % of
the run without the mistake (`mistakes.csv`). The file of precipitation that is
wrong or missing has 7.5% of the rain of these days.

| mistake | what EF5 says | `missingQPE` | rain, % | outflow, % |
|---|---|---|---|---|
| precipitation over half of the basin | nothing | 0 | 43.4 | 51.2 |
| one cell without a value, in a file of precipitation, of evapotranspiration or of `wm` | nothing | 0 | 100.0 | 100.0 |
| precipitation 500 km further east | nothing | 0 | 100.0 | 100.0 |
| a file of precipitation missing | a line in the log | 1 | 92.5 | 90.2 |
| a file of evapotranspiration missing | a line in the log | 0 | 100.0 | 100.4 |
| a file of precipitation in Float64, or in tiles | a warning | 1 | 92.5 | 90.2 |
| a file of precipitation with PlanarConfiguration 2, or in a compression that EF5's libtiff does not know | nothing | 0 | 92.5 | 90.2 |
| `wm` in Float64 | an error, no result, and status 0 | | | |
| `wm` with PlanarConfiguration 2 | nothing | 0 | 100.0 | 32.1 |
| a path with a space | an error, and status 1 | | | |

Rasterio writes PlanarConfiguration 2 with `interleave="band"`, and a profile
that is copied from another file often has that. So a grid that somebody has
read and written again can be all zeros for EF5, and nothing says so.

## EF5 beside DHSVM

One configuration names both models, and one build writes the input of both.
Each model runs twice, the second time from its own state at the end, and the
second runs are compared without their first five days. There is no limit: no
parameter of EF5 is calibrated, DHSVM is not the truth, and no gauge is used.
On 2026-12-29 three forests got other leaves (`leaf_area_2026_12_29.md`), and
all runs of `aorc` that are compared were made again. DHSVM has 5% less flow
there than in the first form of this record, and EF5, which has no canopy, the
flow that it had. So EF5 is now 16% above DHSVM, and was 10%.

- `aorc`: the cases above, water year 2017, with the example's constants for
  DHSVM.
- `stations`: Camp Branch as in T18, 2016 to 2018, with the station file, the
  soil and the vegetation of the present case, whose soil is calibrated for
  DHSVM. The file is not in this repository, so its flows are given in percent
  only.

The flow at the outlet is in the lines "now" of the table above. At the three
reaches inside of T18, 2.90, 1.22 and 0.28 km2, it differs in the same way:
with AORC by +10.3 to +16.5%, and by +7.0 to +16.3% from November to March,
with a daily NSE of 0.60 to 0.66; with the station file by +12.7 to +17.6%, by
-4.3 to -0.1%, and 0.47 to 0.53 (`against_dhsvm.csv`).

Of the water year 2017, in mm over the basin (`against_dhsvm_balance.csv`):

| | DHSVM, pyflwdir | EF5, pyflwdir | DHSVM, GRASS | EF5, GRASS |
|---|---|---|---|---|
| precipitation | 1,187.6 | 1,187.4 | 1,187.6 | 1,187.4 |
| evapotranspiration | 625.1 | 534.0 | 625.5 | 534.1 |
| outflow | 562.4 | 653.4 | 562.1 | 651.3 |
| more in the basin at the end | 0.0 | 0.0 | 0.0 | 2.0 |

EF5's higher flow is the water that DHSVM evaporates more. EF5 takes the
evapotranspiration of grass times `ke`, which is 1 here, and has no canopy that
holds rain. What each difference between the two models is worth was not tried.

**A cold start** is seen for 3 months in EF5 with pyflwdir, for 4 with GRASS,
and for 5 in DHSVM: so long until the flow of every later month is within 5%
of the second run. Both began on October 1, EF5 with a soil half full, DHSVM
at field capacity (`against_dhsvm_months.csv`).

## The evapotranspiration

The equation gives the example of its own report, 29 hours of July 2000 at
Greeley, Colorado, within 0.005 mm in each, the rounding of the table there
(`tests/test_evapotranspiration.py`). The numbers were taken from the
[documentation of
shyft](https://shyft.readthedocs.io/en/latest/content/hydrology/tutorials/penman-monteith-verification-single-method/penman-monteith-verification-single-method.html),
which repeats them. The second program computes the water year from the weather
again and is within 0.0002 mm in every hour, but for the six or so in which the
net radiation is so close to 0 that a last digit decides between day and night
(`balance.csv`).

It is an equation for hours. From means of the weather over longer steps it
gives less, so more than six hours are refused (`evapotranspiration.csv`, the
mean of the cells of AORC):

| step, h | 1 | 2 | 3 | 4 | 6 | 12 | 24 |
|---|---|---|---|---|---|---|---|
| the year, mm | 859.1 | 852.2 | 845.9 | 829.1 | 838.2 | 696.5 | 694.6 |
| against hours, % | | -0.8 | -1.5 | -3.5 | -2.4 | -18.9 | -19.2 |

## What this does not show

- Nothing about snow. In this year 2.0% of the precipitation falls at 1 degC
  or below, and EF5 takes it as rain.
- Nothing about the true flow: two models are compared, and no gauge.
- One basin of 3.4 km2 with cells of 28 m, and steps of an hour.
- The parameters are not calibrated. `ke`, `im` and the roughness of the
  ground have no data behind them in this package.
- A published set of parameters was not used. The one for the United States
  states no terms (PLAN.md, section 7).
