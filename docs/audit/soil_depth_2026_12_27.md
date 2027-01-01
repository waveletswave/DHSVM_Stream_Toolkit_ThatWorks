# Soil depth and cut depths (T13), 2026-12-27

DHSVM-PNNL `e6f333d`, wader `ecd5ca3`, pyflwdir 0.6.0, GRASS 8.3.2, SSURGO as
Soil Data Access gave it on 2026-12-27. Scripts:
`scripts/acceptance/t13_soil_depth.py` and
`scripts/acceptance/t13_ssurgo_depth.py`; tables in `soil_depth_2026_12_27/`.
Issue #53; the design is in PLAN.md 2.7.

`casewright` is the name that Forktail had until January 1, 2027.

Two cases, each with all it has now. Chiwawa is PNNL's case: 1970-10-01 to
1971-10-01 in 3-hour steps, 55,046 basin cells of 90 m, root zones that add
up to 0.40 m, and a soil depth map of 0.97 to 1.52 m. Camp Branch is the
calibrated case of `standalone_CA` as `t09_camp_branch_flows.py` sets it up
with this package's network, once for each routing engine: 2016-01-01 to
2018-12-31 in hourly steps, 4,334 basin cells of 28 m, root zones that add up
to 1.90 m, and the soil depth map of the earlier pipeline, 2.00 to 3.31 m.

The earlier pipeline (`standalone_CA/pipeline/soildepth.py`) computes PNNL's
formula with a least depth of 2.0 m and a greatest of 6.0 m, on a DEM that is
cut to the basin, with the slope of GRASS.
`scripts/diagnostics/chiwawa_ef5/build_networks.py` ran it on Chiwawa. Every
map of this package is made here with the same two depths and PNNL's other
numbers. They are the numbers of the Camp Branch case; on Chiwawa they serve
the comparison and are no proposal for that basin (see the soil survey
below).

## The formula against the earlier pipeline's map: accepted

A cell counts as inside the basin when its eight neighbours are basin cells.
Depth of this package minus that of the earlier pipeline, m
(`map_agreement.csv`):

| map of this package | cells | count | mean | from | to | more than 0.01 m apart |
|---|---|---|---|---|---|---|
| Chiwawa, on PNNL's DEM | inside the basin | 53,331 | 0.0000 | | | none; the largest difference is 4.8e-07 m |
| | at the edge, every neighbour has an elevation | 1,703 | +0.1536 | -0.4962 | +1.6147 | 1,332 |
| | at the edge, a neighbour has no elevation | 12 | +0.4336 | +0.1151 | +0.9274 | 12 |
| Camp Branch, on the DEM of the earlier pipeline | inside the basin | 4,016 | 0.0000 | | | none; the largest is 2.4e-07 m |
| | at the edge, a neighbour has no elevation | 318 | +0.3302 | -0.1012 | +1.0992 | 308 |
| Camp Branch, as `casewright build` writes it from the DEM of `tests/fixtures/camp_branch` | inside the basin | 4,016 | -0.0003 | -0.0274 | +0.0168 | 72, none above 0.1 m |
| | at the edge, every neighbour has an elevation | 318 | +0.2340 | -0.1565 | +1.1348 | 296 |

The build was made with each engine. The two basins differ by a few cells
(4,276 cells with pyflwdir, 4,297 with GRASS), and the two soil depth maps
are the same file, byte for byte: with PNNL's weight of 0 for the drainage
area nothing in the formula depends on the engine.

Where the maps differ, and why:

- **At the edge of the basin** the earlier pipeline had no slope. GRASS gives
  none to a cell next to a cell without elevation (reported: manual of
  `r.slope.aspect`), and `slope_fill.py` put the mean slope of the neighbours
  there. This package takes the slope from the terrain, which goes on beyond
  the basin on PNNL's DEM and on the fixture DEM. The mean of the neighbours
  is too steep for these cells, by 5.6 degrees on Chiwawa and 6.9 on Camp
  Branch (next section), so the soil of this package is deeper there, by 0.15
  and 0.23 m on average.
- **Inside the basin with `casewright build`** 72 cells are more than 0.01 m
  apart, 0.027 m at most. The fixture DEM is another cut of 3DEP than the DEM
  of the earlier pipeline: the two differ in 4,333 of the 4,334 basin cells,
  by 0.165 m on average and 0.803 m at most (`elevation.csv`).

## The slope where a neighbour has no elevation

A basin cell lacks a neighbour only where the DEM ends at the basin or has a
hole: the standard case keeps the terrain around the basin, and `casewright
build` had no such cell on Camp Branch. On PNNL's Chiwawa DEM 12 basin cells
lie at its edge, and the DEM of the earlier pipeline ends at the basin, so
318 cells of Camp Branch lack a neighbour there.

Four rules were tried (`edge_rule.csv`). The terrain outside each basin was
hidden, the slope of the cells at the edge estimated by each rule, and the
estimate compared with the slope from the whole DEM. The error in depth is
that of the formula with 2 and 6 m.

| rule for a missing neighbour | Chiwawa, 1,703 cells: slope error, mean / RMS, degrees | depth error, mean / RMS / largest, m | Camp Branch, 318 cells: slope error | depth error |
|---|---|---|---|---|
| as high as the cell (this package) | -2.02 / 5.79 | +0.042 / 0.198 / 1.367 | -2.81 / 4.40 | +0.094 / 0.166 / 0.632 |
| the mean slope of the neighbours (the earlier pipeline) | +5.62 / 10.18 | -0.154 / 0.293 / 1.615 | +6.91 / 9.48 | -0.235 / 0.343 / 1.135 |
| on the line from the opposite neighbour through the cell | +6.24 / 10.41 | -0.139 / 0.262 / 1.767 | +3.60 / 4.92 | -0.135 / 0.205 / 0.794 |
| the plane that fits the cells that are there | +6.20 / 10.14 | -0.142 / 0.261 / 1.753 | +3.18 / 4.54 | -0.124 / 0.198 / 0.776 |

The mean slope of these cells from the whole DEM is 20.2 degrees on Chiwawa
and 17.8 on Camp Branch. "As high as the cell" has the smallest error on
both basins and is the only rule that errs to the gentle side. It is also
what the Slope tool of ArcGIS does, on which PNNL's script runs (reported:
ArcGIS 10.2 help, "How Slope works"). The build counts the cells it was used
for and names them in a note.

## PNNL's own map of Chiwawa is not the formula's

PNNL's `soild.bin` holds four depths in the 55,046 basin cells, from 0.97 to
1.52 m (`maps.csv`). The formula gives 46,076 different depths in the same
cells. So that map was not made by `soildepthscript.py`, and the formula can
be checked cell by cell only against the map of the earlier pipeline. Where
PNNL's map comes from is open. Its largest depth, 1.52 m, is the depth to
which the soil survey describes the soils of this basin (below); that it was
made from soil survey data is a guess.

## The map a case has now, through `map: file`: accepted

The soil depth map of each case was given to the package as a raster, with
the -9999 that both maps hold outside the basin declared as missing
(`present_map.csv`, `same_output.csv`).

| | Chiwawa | Camp Branch |
|---|---|---|
| basin cells that come back with the 4-byte number they had | all 55,046 | all 4,334 |
| cells outside the basin, -9999 before, now with the depth of the nearest cell that has one | 72,454 | 1,734 |
| output files of DHSVM, against the run with the map of the case | all 10 the same, byte for byte | all 10 the same, with each engine |

So a case keeps its soil depth map through this package, and the depths that
the package writes outside the basin do not reach the results.

## Soil deeper than the layers: accepted

- wader's `DHSVM-MAP-003` passes on every input of this record
  (`wader.csv`). With the maps of this package the soil is deeper than the
  root zones by at least 1.6 m on Chiwawa and 0.1 m on Camp Branch, whose
  layers add up to 1.90 m under a least depth of 2.0 m.
- A map that is not deeper than the layers in a basin cell stops
  `casewright build`; the message gives the number of such cells, their share
  of the basin and the shallowest depth
  (`test_soil_no_deeper_than_its_layers_stops`,
  `test_build_stops_at_soil_that_is_too_shallow`). The comparison is made on
  the numbers as DHSVM holds them, the depth in 4 bytes.
- A depth that is no number, which DHSVM's own test lets pass
  (`CheckOut.c:139-146`), is refused by the standard case and by the writer
  (`test_soil_depth_that_a_case_refuses`,
  `test_soil_depth_that_dhsvm_cannot_take`).

One more case was read in the source and needs no check. DHSVM divides by
the difference between the soil depth and the `Depth Threshold` of the soil
class when the water table is at or below that threshold
(`CalcTransmissivity.c:75-81`), so a soil exactly as deep as the threshold
looked like a division by 0. Both calls that a case of v0.1 reaches pass a
water table above the depth they pass: the soil depth in a cell without a
channel, where the bank height is 0, and the cut depth in a channel cell
(source: `RouteSubSurface.c:198-205`, `273-282`). The difference is above 0
there. Only a road cut as deep as the soil could make it 0, and v0.1 writes
no road files (PLAN.md, section 4).

## Cut depths: accepted

`cut_depths.csv`. The cut depths are compared with the soil depth of their
cells as 4-byte numbers, and the logs of DHSVM are searched for the line it
prints when it replaces one (`channel_grid.c:297-301`).

| case, network | soil depth map | cut depths | channel cells | cut depth, m: least / median / largest | largest part of the soil depth | above the soil depth | replaced by DHSVM |
|---|---|---|---|---|---|---|---|
| Chiwawa, PNNL's | PNNL's | PNNL's | 4,566 | 0.92 / 1.30 / 1.44 | 0.950 | 0 | 0 |
| Chiwawa, PNNL's | this package's | 0.95 x it, written into PNNL's file | 4,566 | 1.90 / 2.76 / 5.04 | 0.950 | 0 | 0 |
| Chiwawa, pyflwdir | this package's | this package's | 4,113 | 1.90 / 2.72 / 5.04 | 0.950 | 0 | 0 |
| Chiwawa, GRASS | this package's | this package's | 3,660 | 1.90 / 2.74 / 5.04 | 0.950 | 0 | 0 |
| Camp Branch, pyflwdir | the earlier pipeline's | 0.95 x it (T09) | 284 | 1.94 / 2.56 / 3.13 | 0.950 | 0 | 0 |
| Camp Branch, pyflwdir | `casewright build` | `casewright build` | 284 | 1.94 / 2.57 / 3.14 | 0.950 | 0 | 0 |
| Camp Branch, GRASS | the earlier pipeline's | 0.95 x it (T09) | 244 | 1.97 / 2.59 / 3.09 | 0.950 | 0 | 0 |
| Camp Branch, GRASS | `casewright build` | `casewright build` | 244 | 1.97 / 2.59 / 3.09 | 0.950 | 0 | 0 |

Under the new map PNNL's own cut depths are at most 0.72 of the soil depth
(the runs `earlier` and `map` below). The runs `file` have the numbers of
their case.

wader's nine rules for the network pass without a finding on every input
with a network of this package, on both basins and with both engines. With
PNNL's network they say what they say of PNNL's case: all pass but
`DHSVM-NET-013`, which gives one warning about PNNL's own network file
(`wader.csv`).

## The cells where a term of the formula ends

A term makes no difference among the cells at or above its maximum: every
slope of 30 degrees or more counts as 30, every elevation of 1500 m or more
as 1500. `casewright build` prints the share of the basin for each term, and
the manifest holds it (`maps.csv`):

| basin cells | Chiwawa | Camp Branch, basin of pyflwdir | basin of GRASS |
|---|---|---|---|
| at or above 30 degrees | 24.9% | 30.1% | 30.0% |
| at or above 1500 m | 40.6% | 5.7% | 5.7% |

On Chiwawa the elevation says nothing about the depth in two fifths of the
basin with PNNL's 1500 m. Both maxima can be set in the configuration.

The issue gave 25.6% for the slope on Chiwawa. That share was counted with
the slope of the earlier pipeline (`chiwawa_ef5_2026_12_25/terrain.csv`),
which is the same inside the basin and too steep at its edge (above).

## DHSVM on Chiwawa

Only the soil depth map and the stream files change. Flow at the outlet,
m3/s (`runs.csv`):

| run | soil depth map | network and cut depths | started from | first month | its first five days | its other 26 days | the year after its first five days |
|---|---|---|---|---|---|---|---|
| `pnnl` | PNNL's, 0.97 to 1.52 m | PNNL's | the state of the case | 10.19 | 55.91 | 1.39 | 17.78 |
| `file` | PNNL's, through `map: file` | PNNL's | the state of the case | 10.19 | 55.91 | 1.39 | 17.78 |
| `earlier` | the earlier pipeline's, 2.0 to 5.3 m | PNNL's | the state of the case | 10.11 | 55.69 | 1.34 | 14.92 |
| `map` | this package's, 2.0 to 5.3 m | PNNL's | the state of the case | 10.11 | 55.69 | 1.34 | 14.90 |
| `map_cut` | this package's | PNNL's network, 0.95 x the soil depth | the state of the case | 10.40 | 56.05 | 1.62 | 15.00 |
| `pyflwdir` | this package's | this package's, pyflwdir | the state of the case | 9.18 | 48.30 | 1.66 | 15.05 |
| `grass` | this package's | this package's, GRASS | the state of the case | 6.42 | 31.29 | 1.64 | 14.86 |
| `pnnl` | PNNL's | PNNL's | its own state after a year | 5.00 | 5.56 | 4.89 | 18.96 |
| `pnnl` | PNNL's | PNNL's | its own state after two years | 5.02 | 5.59 | 4.91 | 18.96 |
| `map_cut` | this package's | PNNL's network, 0.95 x the soil depth | its own state after a year | 9.30 | 9.99 | 9.16 | 18.79 |
| `map_cut` | this package's | PNNL's network, 0.95 x the soil depth | its own state after two years | 9.36 | 10.07 | 9.22 | 18.81 |

TASKS.md gives 10.19 m3/s for the first month of PNNL's case and 10.11 with
only the soil depth of the earlier pipeline (reported, review of #33). Both
are reproduced, and the map of this package gives the same 10.11.

The first month says little about the soil depth. `pnnl` from the state of
the case and from its own state a year later have the same input and the
same weather: the first has 55.91 m3/s in its first five days and the second
5.56. So most of the 10.19 is water that the state files of the case release
in the first days, whatever the soil depth is. The two runs with a network
of this package start with 0.05 m of water in every reach, as in T11,
because the channel state of the case names PNNL's reaches. That is why
their first five days differ from the others, and their other 26 days do
not.

### The range of depths

Flow volume with the map of 2 to 6 m and its cut depths (`map_cut`) against
PNNL's case (`pnnl`), %. The low flow is the 5th percentile of the daily
flow, the highest steps are the 1% of the steps with the highest flow of
each run, the last column is the Nash-Sutcliffe efficiency of the daily
flow; the first five days are dropped (`flow_change.csv`).

| both started from | point | year | November to March | low flow | highest 1% of steps | daily NSE |
|---|---|---|---|---|---|---|
| their own state after a year | outlet | -0.87 | +98.42 | +107.39 | -22.96 | 0.9280 |
| | 259 km2 | -0.84 | +88.73 | +101.50 | -22.90 | 0.9387 |
| | 113 km2 | -0.87 | +89.32 | +103.56 | -18.51 | 0.9422 |
| | 30 km2 | -1.00 | +73.98 | +98.09 | -20.77 | 0.9244 |
| their own state after two years | outlet | -0.81 | +98.77 | +107.68 | -22.95 | 0.9280 |
| the state of the case | outlet | -15.68 | +17.88 | +31.16 | -35.64 | 0.8596 |

Soil of 2.0 to 5.3 m in place of 0.97 to 1.52 m lowers the volume of the
year by 0.8 to 1.0%, doubles the flow from November to March at the outlet
and takes 23% from its highest steps. Started from the state of the case
the same change seems to cost 16% of the year: that state was made for the
shallow soil. A second year of spin-up changes no number of the first line
by more than 0.4 points.

### Single changes

Each line compares two runs with the same range of depths, both from the
state of the case; flow volume at the outlet, %, with the range over the
three interior points in brackets.

| what differs | year | November to March | daily NSE at the outlet |
|---|---|---|---|
| the depths at the edge of the basin: this package's map against the earlier pipeline's, PNNL's cut depths | -0.12 (-0.17 to -0.11) | +0.03 (-0.00 to +0.03) | 1.0000 |
| the cut depths: 0.95 x the new soil depth against PNNL's, which are at most 0.72 of it | +0.63 (+0.21 to +0.40) | +12.84 (+6.02 to +8.42) | 0.9995 |
| the network: pyflwdir against PNNL's, each with 0.95 x the soil depth | +0.37 (-0.08 to +0.16) | +1.52 (+0.18 to +0.68) | 0.9998 |
| the network: GRASS against PNNL's | -0.89 (-0.93 to +3.69) | +0.11 (-1.45 to +2.48) | 0.9996 |

- The 1,715 cells at the edge, where this package and the earlier pipeline
  differ, move no number of the comparison by more than 0.3%
  (`flow_change.csv`).
- A soil depth map without its cut depths is half a change. With the new map
  and PNNL's old cut depths the channels reach 0.72 of the soil depth at
  most. With cut depths made from the new map the basin gives 13% more from
  November to March. `casewright build` makes them from the map it writes.
- With the deeper soil the networks of this package stay within the limits
  of T11 against PNNL's network: 5% at the outlet and at the 259 and 113 km2
  points, 10% at the 30 km2 point, for the year and for November to March,
  with both engines. The largest values are those of GRASS at the 30 km2
  point, +3.69 and +2.48%; T11 had +3.82 and +3.67 there.

## DHSVM on Camp Branch

The map and the cut depths that `casewright build` writes (`build`) against
the earlier pipeline's map with 0.95 x its depth (`earlier`), on the same
network; flow volume at the outlet, %:

| engine | both started from | whole period | November to March | low flow | highest 1% of hours | daily NSE |
|---|---|---|---|---|---|---|
| pyflwdir | their own state after a year | -0.07 | -0.06 | +0.39 | -0.08 | 1.0000 |
| pyflwdir | their own state after two years | -0.07 | -0.05 | +0.37 | -0.08 | 1.0000 |
| pyflwdir | the state of the case | -0.10 | -0.10 | +0.44 | -0.09 | 1.0000 |
| GRASS | their own state after a year | -0.07 | -0.07 | +0.49 | -0.07 | 1.0000 |
| GRASS | their own state after two years | -0.07 | -0.06 | +0.45 | -0.07 | 1.0000 |
| GRASS | the state of the case | -0.10 | -0.10 | +0.15 | -0.08 | 1.0000 |

The map of this package differs from the earlier one at the edge of the
basin and through the other cut of the DEM. Flow volumes move by 0.1% and
the low flow by 0.5% at most.

All 25 runs of this record ended with status 0. The largest mass error is
0.143 mm on Chiwawa and -0.093 mm on Camp Branch (`runs.csv`).

## Beside the soil survey

A comparison only: no map is made from it. For every basin cell the script
takes the SSURGO map unit at the centre of the cell and, of that map unit,
the component with the largest share. On average that component covers 62%
of its map unit on Chiwawa and 52% on Camp Branch. Of the component it reads
the depth to bedrock, the depth to the first restrictive layer of any kind,
and the depth to which the survey describes it. Forty cells of each basin
were also sent to the service as points, and all 80 lie in the map unit that
the script gave them (`ssurgo_areas.csv`).

| | Chiwawa, survey area WA608 | Camp Branch, NC113 |
|---|---|---|
| bedrock listed, share of the basin cells | 47.4% | 29.7% |
| its depth: median (5th to 95th percentile) | 0.99 m (0.00 to 2.03) | 0.38 m (0.00 to 0.91) |
| cells with bedrock at the surface (rock outcrop) | 8,402 | 265 |
| a restrictive layer of any kind, share of the basin cells | 84.7% | 29.7% |
| its depth: median (5th to 95th percentile) | 0.84 m (0.00 to 1.32) | 0.38 m (0.00 to 0.91) |
| the survey describes the soil down to, median | 1.52 m | 2.03 m |
| soil depth of this package with 2 and 6 m: median (5th to 95th percentile) | 2.30 m (2.00 to 3.63) | 2.34 m (2.04 to 2.83) |
| the map of the case: median (5th to 95th percentile) | PNNL's, 1.37 m (0.97 to 1.52) | the earlier pipeline's, 2.34 m (2.03 to 2.79) |

On Chiwawa the first restrictive layer is a strongly contrasting textural
stratification in 37.4% of the basin, lithic bedrock in 32.5% and paralithic
bedrock in 14.9%; on Camp Branch it is lithic bedrock in every cell that has
one (`ssurgo_kinds.csv`).

Each map beside the bedrock of the survey, in the cells where the survey
lists it (`ssurgo_against_maps.csv`):

| map | cells | the map is deeper in | map minus survey, median |
|---|---|---|---|
| Chiwawa, this package with 2 and 6 m | 26,078 | 98.6% | +1.43 m |
| Chiwawa, PNNL's | 26,078 | 83.7% | +0.53 m |
| Camp Branch, this package with 2 and 6 m | 1,288 | 100.0% | +1.75 m |
| Camp Branch, the earlier pipeline's | 1,288 | 100.0% | +1.75 m |

- On Chiwawa 2 and 6 m put the bottom of the soil below the survey's bedrock
  in nearly every cell that has one, and give a median depth of 2.30 m where
  PNNL's own map has 1.37 m. The range of one basin is not the range of
  another, and the flow follows it (above). That is why the least and the
  greatest depth have no default.
- On Camp Branch the survey lists no restrictive layer in 70.3% of the basin
  within the 2.03 m it describes, which does not contradict 2.0 to 3.6 m. In
  the other 29.7% its largest component has lithic bedrock at 0.38 m in the
  median, and both maps are 1.75 m deeper there. The range of this case was
  set in its calibration (reported: comment in
  `standalone_CA/pipeline/soildepth.py`), and this record does not judge it.

## What follows

- With the same two depths the formula of this package gives the map of the
  earlier pipeline in every cell inside the basin. At the edge it differs,
  because it reads the terrain beyond the basin. That moves no flow number
  by more than 0.3% on Chiwawa; on Camp Branch, with another cut of the DEM
  as well, flow volumes move by 0.1% and the low flow by 0.5%.
- The least and the greatest depth decide the map, and with it the flow
  between storms. They are the user's, for each basin.
- A case that keeps its soil depth map gives it as a raster (`map: file`).
  PNNL's Chiwawa case can only be kept this way: its map is not the
  formula's.
- Cut depths belong to the soil depth map and are made with it.
- Runs with different soil depths are compared from their own states, like
  runs with different soil values (AGENTS.md, "Comparing flows").
- The first month of a run from the state files of the Chiwawa case is five
  days of that state's water and 26 days of low flow. The first-month
  numbers that TASKS.md lists for T16 are such means.

## What this does not show

- Every comparison is between two model runs. No observed flow is used, so
  nothing here says which range of depths is nearer to a basin.
- The formula is a rule of thumb. Its weights, maxima and powers are PNNL's
  defaults; no other numbers were run. The term for the drainage area has
  PNNL's weight 0 and is covered by tests only. With another weight the map
  would depend on the routing engine through that area.
- `map: uniform` and a raster on another grid than the case's are covered by
  tests only.
- The survey depths are those of the largest component of a map unit, which
  is about half of it, and the survey describes the soil to 1.52 m and 2.03 m
  only. It cannot confirm or refute the depth of soil below that.
- Where PNNL's Chiwawa map comes from was not found.
