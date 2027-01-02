# Tasks

Each task is one pull request; how a task runs is in
[AGENTS.md](../../AGENTS.md), and the reasons are in [PLAN.md](PLAN.md)
(section numbers below refer to it). Tasks marked **wader** are done in the
[wader](https://github.com/waveletswave/wader) repository, all others here.

Status: `open`, `PR #n`, `done`. Update it in the pull request of the task. A
task without a status is open.

## Milestones

| dates | milestone | tasks | gate |
|---|---|---|---|
| 12/26 | M0 freeze and skeleton | T01-T05 | |
| 12/26-28 | M1 standard case, terrain, network | T06-T11 | if T08 or T11 fails, fix the network before M2 |
| 12/29-31 | M2 soil, vegetation, forcing, state, configuration | T12-T16 | if forcing fails the conservation test, v0.1 supports local files only, stations and grids |
| 1/1-2 | M3 DHSVM end to end | T17-T19 | if it does not run, M4 keeps only the uniform-rain test |
| 1/3-4 | M4 EF5/CREST | T20-T22 | |
| 1/5-7 | M5 gauge comparison, documentation, the DEM from 3DEP, release | T23-T26 | |

Each milestone ends with a check report that someone outside the work can
read.

When time is short, drop in this order: T22; T23; downloads (local files
only); the real-forcing run of T20, keeping T10. Never drop T04, T05, T08, T17
or T18. The runs with a second routing engine in T08, T11 and T18 are part of
those tasks: drop other tasks before them.

## M0

| task | what | accepted when | status |
|---|---|---|---|
| T01 | Tag `d806329` | the tag `toolkit-2026.9.0` is on GitHub | done |
| T02 | Package skeleton: command line, YAML configuration, CI | `pip install` in a clean environment gives a working command; the 31 earlier tests pass | done |
| T03 | Plan, tasks, AGENTS.md, PROVENANCE.md, PNNL notice | any task can be taken up from the repository alone | done |
| T04 | **wader**: classes valid in every cell (`DHSVM-MAP-002`) | finds class 0 outside the basin | done |
| T05 | **wader**: outlet rule (extends `DHSVM-NET-006`) | finds the early exit on Chiwawa; the repaired network passes | done |

T04 and T05 come before T08. If they are late, T08 is accepted with this
package's own outlet check and checked again when the rules exist. They are in
wader since `ecd5ca3`; what they find on the cases of this repository is in
`docs/audit/wader_recheck_2026_12_26.md`.

## M1

**T06 Standard case: grid, terrain, network, manifest.** Section 2.1. Defines
the variables, their units and metadata, writing and reading.
- Accepted when: a case survives writing and reading unchanged; each reserved
  but unimplemented option (longitude/latitude grid, different routing
  resolution, unstructured mesh) stops with an error that names it.
- Status: done (PR #41).

**T07 Move the network code, unchanged.** `segments_from_raster.py`,
`channelclass_standalone.py`, `network_files.py`, as importable modules
without path settings read at import. Needs no GRASS: the regression fixture
starts from the five GRASS rasters. The class table is adapted from PNNL; see
PROVENANCE.md.
- Accepted when: the three Camp Branch stream files are byte-identical to
  `standalone_CA/tests/fixtures/CA_28m/expected/`.
- Status: done (PR #42).

**T08 Routing engines, route before clipping, outlet rule.** Sections 2.3,
3.1, 3.2. An interface with two engines, pyflwdir (default) and GRASS. The
polygon picks the outlet and the basin is derived from the flow directions.
The package has no comparison with a reference slope, unlike `slope.py`.
The unclipped Camp Branch DEM was rebuilt from 3DEP
(`tests/fixtures/camp_branch/`).
- Accepted when, **with both engines**: Chiwawa has one outlet, at (418, 262);
  Camp Branch has one, at its lowest place, in the cell with its center at
  x 268520.3, y 3894493.6 (EPSG:32617), which is (68, 68) on the clipped
  grid. On a DEM with other cells, one cell away is right too.
- Test: the Chiwawa mask moved one cell north still gives one outlet at
  (418, 262).
- Test: a polygon that touches a larger river, or a neighboring river with a
  basin of the same size, still gives the right basin; a polygon that is no
  basin stops. The overlap limit is explained in
  `docs/audit/routing_2026_12_26.md`.
- Test: on a DEM clipped to the basin, an outlet more than 3 cells from the
  lowest place of the polygon stops the run.
- Test: a network that breaks the outlet rule stops, and runs when the
  configuration allows it. The number of outlets alone is not enough: a fully
  reversed network has one outlet too, at a headwater.
- Checked again with wader `ecd5ca3`, which has the rule of T05:
  `DHSVM-NET-006` passes with both engines on both basins
  (`docs/audit/wader_recheck_2026_12_26.md`).
- Status: done (PR #43).

**T09 Channel slope, width and depth, cut depth, shortest reach.** Sections
2.3 and 3.3.
- Accepted when: `DHSVM-NET-010` gives no warning; no cut depth exceeds the
  soil depth of its cell; the Camp Branch flows with the old and new cut depth
  are compared, year and November to March, and the default is confirmed by
  the maintainer from that comparison.
- The comparison is in `docs/audit/channels_2026_12_26.md`: volumes differ by
  0.2% (year) and 0.7% (November to March); with the old 0.10 m low flows are
  11% lower and the highest hours 12% higher.
- The lower limit for bank height in `DHSVM-NET-010` is a plausibility
  value of wader, not a limit of DHSVM. If a reach falls below it, report
  that to wader; do not deepen the channel to pass. With wader `8f14c04`,
  where the limit was 0.15 m for every reach, this happened on Camp Branch
  and, with GRASS, on Chiwawa (`docs/audit/channels_2026_12_26.md`). wader
  `ecd5ca3` judges a bank height by the size of the stream, and all four
  networks pass without a warning. It does not judge a reach with less than
  10 km of channel upstream, so on Camp Branch no bank height is judged
  (`docs/audit/wader_recheck_2026_12_26.md`).
- Status: done (PR #45). The maintainer confirmed 0.95 x soil depth on
  2026-12-26.

**T10 EF5 terrain files and uniform-rain test.** Section 3.4.
- Accepted when: every basin cell reaches the outlet (the log says
  `Walked N (out of N) nodes`), and the outlet volume is within 1% of the
  rain, on Chiwawa and Camp Branch.
- Status: done (PR #46), `docs/audit/ef5_uniform_rain_2026_12_26.md`.

**T11 Chiwawa interior benchmark.** Section 3.1, same setup and points.
- Accepted when, against PNNL's network, for the year and for November to
  March: within 5% at the outlet and at the 259 and 113 km2 points, within 10%
  at the 30 km2 point, **with both engines**, reported side by side with
  outlet position and reach count.
- The limits hold for a cut depth of 0.95 x soil depth, as in PNNL's network,
  whatever T09 chooses as the default. Another default is reported next to
  it, without a limit: a channel depth from hydraulic geometry gave -7.0 and
  -7.3% for November to March at the outlet with a correct network (reported,
  review of #33).
- Status: done (PR #47), `docs/audit/chiwawa_flows_2026_12_26.md`.
- Found with the second pass of this benchmark on 2026-12-27: DHSVM leaves
  water on the ground where its own flow directions lead to no channel.
  `forktail build` checks a case for DHSVM for it and stops (issue #58;
  PLAN.md 2.3, `docs/audit/stranded_water_2026_12_27.md`).

## M2

**T12 Soil map and hydraulic parameters.** PLAN.md 2.6; issue #52. The
maintainer chose SOLUS100 on 2026-12-26. Two pull requests: the class table
with the maps `uniform` and `file`, then the SOLUS100 download (PLAN.md 2.10
for what holds for every download).
- Accepted when: every class has parameters with a source; every cell of the
  grid, outside the basin too, has a valid class.
- Accepted when, with the values of the present input files given in the
  configuration: the numbers of `[SOILS]` and the class map are the present
  ones on Chiwawa and Camp Branch, and DHSVM writes the same output files.
- Accepted when, with SOLUS100: every cell of both grids has a class, sandy
  loam in about 100% of both basins as measured on 2026-12-26; wader's
  `DHSVM-MAP-001` and `DHSVM-MAP-002` pass; the kept files have a name that is
  made from every parameter of the request, and a second build from them,
  without a network, gives identical files.
- Reported, without a limit: the flow with the default table, for a uniform
  class and for the classes of SOLUS100. From November to March both give 21
  to 30% less on Chiwawa and 11% more on Camp Branch than the present values.
- Status: done (PR #57, `docs/audit/soil_2026_12_27.md`; PR #65 for the
  download, `docs/audit/solus100_2026_12_27.md`).

**T13 Soil depth.** PLAN.md 2.7; issue #53. The PNNL terrain formula with
configurable parameters, a local raster, or one depth. Bedrock-depth data
serve as a comparison only. Adapted from PNNL; see PROVENANCE.md.
- Accepted when: soil is deeper than the roots in every basin cell; cut depths
  are recomputed from the new map.
- Accepted when, with the 2 and 6 m of the earlier pipeline: the map is that
  pipeline's within 0.01 m in every cell inside the basin, on Chiwawa and
  Camp Branch; no cut depth exceeds the soil depth of its cell; wader's
  `DHSVM-MAP-003` and its network rules pass.
- Accepted when, with the map a case has now given as a raster: every basin
  cell keeps its depth, and DHSVM writes the same output files.
- Reported, without a limit: the flow with another range of depths. On
  Chiwawa 2 to 6 m in place of PNNL's 0.97 to 1.52 m double the flow at the
  outlet from November to March and lower the year's by 0.9%.
- Status: done (PR #60), `docs/audit/soil_depth_2026_12_27.md`.

**T14 Vegetation: class map, parameter table, LAI, fire scenarios.** PLAN.md
2.8; issue #54. Two pull requests: the class table with the maps `uniform`
and `file` and the burn classes, then the Annual NLCD download with its
table. Burn severity classes follow the existing RdNBR scripts in `qgis_CA/`.
- Accepted when: root fractions sum to 1; monthly LAI is in a plausible range,
  with its source; every cell of the grid has a valid class.
- Accepted when, with the values of the present input files given in the
  configuration: the numbers of `[VEGETATION]` and the class map are the
  present ones on Chiwawa and Camp Branch, and DHSVM writes the same output
  files.
- Accepted when, with the limits of the earlier scripts: every basin cell of
  Camp Branch has the burn class of the earlier map, for all three maps.
- Accepted when, in runs of one day, the package refuses what stops DHSVM and
  writes what does not.
- Accepted when, with Annual NLCD: every cell of both grids has the class that
  the map has at the center of the cell; the shares of 2025 are those measured
  on 2026-12-26; in the table for its classes no overstory is without leaf
  area, no leaf area index is above 8, and every value has its source; wader's
  `DHSVM-MAP-001` and `DHSVM-MAP-002` pass; a second build without a network
  gives identical files; and DHSVM runs to the end on both basins, with
  classes without trees and without any canopy too.
- Reported, without a limit: the flow with each kind of canopy, and with the
  land cover and the table of Annual NLCD. Without any canopy the flow from
  November to March is 24 to 40% higher on Chiwawa, and the low flow 86%
  higher on Camp Branch.
- Changed on 2026-12-29 (issue #80): the overstory of deciduous forest, mixed
  forest and woody wetland has the season that was measured in 14 deciduous
  forests, in the place of Noah-MP's. Accepted when: two programs that share
  no code compute the twelve months from the measurements; nothing else in
  the table changes; a case with vegetation values of its own is the same,
  byte for byte; and DHSVM runs to the end on both basins again.
- Status: done (PR #62, `docs/audit/vegetation_2026_12_27.md`; PR #66 for the
  download, `docs/audit/nlcd_2026_12_27.md`; the season of the leaves,
  `docs/audit/leaf_area_2026_12_29.md`).

**T15 Forcing: point stations and grids; local files first, then AORC.**
PLAN.md 2.5; issue #55. Two pull requests: stations and grids from local
files, then AORC, fetched for the basin and cached.
- Both forms are read: one or more point stations, each with its position and
  elevation, and a gridded product (time, y, x). The standard case says which
  form it holds, and each adapter writes what its model reads. A station
  elevation given by the user is kept as given; it is reported when it
  differs much from the DEM, never changed.
- Accepted when, with the tables of the present cases in the configuration:
  DHSVM writes the same output files on Chiwawa and Camp Branch.
- Accepted for both forms: a uniform field given as a grid and the same series
  given as one station give the same DHSVM output when lapse rates are 0.
- A grid coarser than the basin works: a basin with no cell center inside it
  still gets the cells around it. Only the cells the basin needs are written,
  and they are counted first: above 1,000 the build stops.
- Accepted when precipitation totals agree with the source to 0.1%, for every
  station and cell and for the basin mean, and one hour of rain at a known
  time arrives in the DHSVM step that holds it, for stamps at the start and
  at the end of the hour and for a model clock that is not UTC.
- Accepted when the build stops for a clock that the sun contradicts, and the
  daily temperature maximum falls in the local afternoon. A shift in time
  leaves totals unchanged, so the total alone is not enough.
- Accepted when, in runs of one day, the package refuses what stops DHSVM or
  gives it numbers that are none, and writes what DHSVM takes.
- AORC, second pull request: cache keys contain every request parameter; a
  second build from the cache gives identical files. AORC stamps an hour of
  rain with its end.
- Accepted when, with AORC: every number of the case is the one that other
  code makes from the bucket, the rain of the year agrees with it to 0.1% in
  every cell and in the mean of the basin in DHSVM, the mean day is warmest in
  the local afternoon in every cell of both basins, and the example of
  `forktail init` with nothing changed builds and runs for the boundary and
  the DEM of Camp Branch.
- Reported, without a limit: how far the terrain behind AORC is from the DEM,
  and what that and the humidity in frost are worth in DHSVM.
- Status: done (PR #63, `docs/audit/forcing_2026_12_27.md`; PR #67 for AORC,
  `docs/audit/aorc_2026_12_27.md`).

**T16 State files and model configuration for any period.**
- Accepted when: start, end and time step agree with the forcing file; nothing
  in the output is specific to Camp Branch. Say how long a warm-up is needed.
  No `Precipitation Multiplier` line: DHSVM does not read that key (PLAN.md,
  section 4).
  First month on Chiwawa: 10.19 m3/s for PNNL's case, 0.73 with only a cold
  start, 10.11 with only the pipeline's soil depth, 0.20 with both, 0.09 with
  the whole input set of the earlier pipeline (reported, review of #33; the
  first and last also in `docs/audit/chiwawa_ef5_2026_12_25.md`).
  The 10.19 and the 10.11 were run again for T13. Of the 10.19, the first
  five days carry 55.91 m3/s and the other 26 days 1.39: most of it is water
  that the state files of the case release at the start. Judge a start by
  the days after the fifth (`docs/audit/soil_depth_2026_12_27.md`).
- The input file sets `Routing Neighbors = 8` and `Outside Basin Value = 0`,
  and the DEM and the mask are those of the standard case: `forktail build`
  checks with them, for eight neighbors, that DHSVM's own flow directions
  lead every cell to a channel (PLAN.md 2.3, issue #58).
- The input file sets `Canopy radiation attenuation mode = FIXED`, for which
  the vegetation entries are made, and no line of it has more than 253
  characters (`forktail.dhsvm.entries`). What
  `forktail.dhsvm.vegetation.notes` says of the classes is printed.
- `[METEOROLOGY]` and the station files come from `forktail.dhsvm.forcing`.
  They need `Gridded Met data = FALSE`, `Outside = TRUE` and `Interpolation`
  as the case says, INVDIST or NEAREST. A record has six numbers, which needs
  `Precipitation Source = STATION`, `Wind Source = STATION`, `Sensible Heat
  Flux = FALSE`, `Precipitation Separation = FALSE` and neither lapse rate
  VARIABLE. The clock of the files is that of `Time Zone Meridian`. What
  `forktail.dhsvm.forcing.notes` says of the stations is printed.
- DHSVM takes the wind of a station as that at `Reference Height`. Where the
  forcing says how high it was measured (`forcing.wind_height_m`), the build
  uses it or says that the two differ.
- Two values of the configuration are judged with the canopies of the case.
  `Reference Height` is above the top of the tallest canopy, or the build
  stops; DHSVM itself goes on and gives NaN from 0.76 of that height down.
  The build says so when the height lies in the layer just above the trees,
  below 1.185 of their height, for which DHSVM's profile of the wind is no
  logarithm. The trunk space of an overstory without an understory ends at
  `Ground Roughness` or above (PLAN.md, section 4).
- Warm-up: a cold start is seen for 7 months on Chiwawa and for 13 on Camp
  Branch (PLAN.md 2.9).
- Status: done (PR #64), `docs/audit/input_set_2026_12_27.md`.

## M3

**T17 wader: rules for soil, vegetation, forcing and configuration.**
- Accepted when: every rule has a case that passes and one that fails.
- Status: done (wader pull requests 7, 8, 10 and 11). With the rules for water
  that reaches no channel (pull request 9), for canopy gaps (12) and for what
  the state files hold (13) wader has 40 rules at `94c5b3c`.

**T18 DHSVM end to end: Chiwawa, Camp Branch, Arrowwood.** Issue #69. Two
pull requests: Chiwawa and Camp Branch, then Arrowwood.
- Accepted when: one command writes the whole input set; wader reports no
  error but those that were listed beforehand, each with its reason; DHSVM
  ends normally with a mass-balance error of the same size as in existing
  runs, at most 0.2 mm in the runs of this package whose flow has a limit.
  The maintainer decided that this is not for the cases of the comparison
  (2026-12-28, after a run in which the error of Arrowwood's present case was
  0.202 mm), nor for the runs of this package without a limit of the flow,
  `end` and `tables` (2026-12-29). In all of these it is at most 1 mm: with
  more, something is broken (added after the runs, with the review of PR #73).
  **Both engines**, compared as in T11.
- Limits of the flow volume (confirmed by the maintainer on 2026-12-28), for
  the whole period, each year and November to March: Chiwawa those of T11;
  Camp Branch 5% at the outlet, at 2.90 and at 1.22 km2, and 10% at 0.28 km2;
  Arrowwood 5% at the outlet. Every case runs twice, the second time from the
  state at its own end, and the second pass is compared.
- Limits inside Arrowwood: 5% at 1.65 and at 0.71 km2 and 10% at 0.13 km2, the
  reaches 17, 15 and 1 of its present network. Issue #69 left these places
  open, to be taken from the maps of the basin before its runs, and gives no
  limit for them. The limits follow those of the other basins, 10% at the
  smallest place, and were committed with the places before the runs (b9bb503).
- **The expected errors are listed before the runs** (decided by the
  maintainer on 2026-12-27). An error that is not on the list fails the task.
  One on the list that does not come means that the list is wrong, and it is
  corrected. The list is in `scripts/acceptance/wader_rules.py`, which every
  acceptance script uses. Of the 40 rules of wader `94c5b3c` two find on
  Chiwawa what is known and kept on purpose, and none has an error for Camp
  Branch or Arrowwood. In the runs of 2026-12-28 every finding came as it is
  listed:

  | rule | with | finding | reason |
  |---|---|---|---|
  | `DHSVM-CFG-001`, the clock of the forcing against the sun | either engine | 1 error | the tables keep PNNL's reading (`stamp: start`, below), which is three hours late. With `stamp: end` the error does not come |
  | `DHSVM-NET-014`, water that reaches no channel | pyflwdir | 8 warnings | the 8 places on the flats of PNNL's DEM that the build names (below) |
  | the same | GRASS | 12 errors | the 12 places that it names with that network |

  For PNNL's own case, which `t15_forcing.py` holds against the list, it has
  one more error: `DHSVM-STA-003`, with 1 error and 3 warnings, finds what is
  wrong in PNNL's first state (PLAN.md, section 7). The package does not start
  from it. The other warnings on that case and on the present one of Camp
  Branch are on the list too; the record of T18 has them in a table.
- How many rules there are is asked of wader (`wader rules`) and stands in no
  script.
- The limits of T11 hold for runs with the soil and vegetation values of the
  present input files, given in the configuration; Camp Branch's carries its
  `Exponential Decrease` of 3.5 and the `Moisture Threshold` of 0.15 of its
  trees, for which the table for Annual NLCD has 0.3. A run with the default
  tables is reported next to it, without a limit: the default soil table alone
  moves the November to March flow on Chiwawa by 21 to 30%
  (`docs/audit/soil_2026_12_27.md`), and that threshold alone the flow of Camp
  Branch by 7% (`docs/audit/leaf_area_2026_12_29.md`).
- On PNNL's Chiwawa DEM the build stops for water that reaches no channel in
  DHSVM: 234 cells with pyflwdir and 997 with GRASS; PNNL's own case has 147.
  A benchmark that keeps this DEM sets `routing.max_stranded_share` and gives
  the count next to the flows. 0.005 is enough for pyflwdir (0.43% of the
  basin) and not for GRASS (1.81%), which needs 0.0182 or more
  (`docs/audit/stranded_water_2026_12_27.md`). Camp Branch has none.
- Runs that differ in soil or vegetation values start each from its own
  state (AGENTS.md, "Comparing flows").
- Chiwawa's tables mark the end of three hours, and PNNL's case reads them as
  the start. A comparison with PNNL's run keeps that reading (`stamp: start`
  with `on_clock_problem: report`); the right one (`stamp: end`) is reported
  next to it (`docs/audit/forcing_2026_12_27.md`).
- Chiwawa keeps PNNL's soil depth map as a raster (`soil.depth.map: file`):
  that map is not the formula's. Camp Branch keeps its 2 and 6 m. Another
  range is reported without a limit (`docs/audit/soil_depth_2026_12_27.md`).
- PNNL's Chiwawa case has terrain shading (`Shading = TRUE`: slope, aspect and
  shadows), and this package writes `FALSE`. The limits of T11 hold against
  PNNL's case with `Shading = FALSE`; the case as PNNL has it is reported next
  to it, without a limit. Without the shading the year has 7% more flow and
  the highest 1% of the steps 27% more (`docs/audit/input_set_2026_12_27.md`),
  and 4 and 29% from the state at the end of each one's own year
  (`docs/audit/check_report_2026_12_29.md`). With the clock and the old snow
  of the case put right as well it is 1% less and 39% more, and nearly all of
  the 39% is light that gets lost in PNNL's maps
  (`docs/audit/terrain_shading_2026_12_30.md`).
- A run is looked at after its warm-up (PLAN.md 2.9), or starts from the state
  at the end of one. PNNL's first state of Chiwawa is none of these: it holds
  57.9 mm of water on the ground (PLAN.md, section 7) and 76.6 mm of snow, and
  without shadows a sixth of that snow is still there after two years.
- Result, with both engines: every value is within its limit. The largest
  difference is -4.45% on Chiwawa, -2.50% on Camp Branch, and on Arrowwood
  +4.15% where 5% is allowed and -5.79% where 10% is. The -4.45% is that old
  snow: against PNNL's case without it in the first state the package differs
  by 0.25% at most with pyflwdir. With GRASS, water that reaches no channel
  and, at one point, more land come to it.
- Every reach of the three networks was compared as well, without a limit. The
  flow follows the area, but the area of a small reach is often another.
- Status: done, `docs/audit/end_to_end_2026_12_28.md`: PR #72 for Chiwawa and
  Camp Branch, PR #73 for Arrowwood. What the review of #73 asked for came
  after them.

**T19 Check report.** One per case: outlets, network, wader findings, flow
comparison, sources and parameters. Issue #76, confirmed by the maintainer on
2026-12-29; the design is in PLAN.md 2.12.
- Accepted when: someone who has not seen the work can read it on its own.
  That reader is the reviewer of the pull request, who gets the report of
  Chiwawa before the code and answers the 18 questions of the issue from it.
- Four cases with both routing engines: Camp Branch with AORC, for DHSVM and
  EF5; Chiwawa; Camp Branch and Arrowwood with the files of their stations.
  A second program computes every number of the reports again, and their
  differences of flow are those of T18. Of 35 mistakes that are made on purpose
  the first page tells 34 by the word of a check. The last one, a flow that is
  moved by 30 days, stays passed, because the limit holds for volumes, and the
  daily NSE beside it tells it. (Issue #76 names ten mistakes. The first form
  of the pull request had 14, and its three reviews tried others that the first
  page did not tell.)
- Chiwawa is compared with PNNL's case without its shadows and with no snow in
  its first state, `no_old_snow` in `t18_end_to_end.py`. That old snow alone is
  worth up to 4.4% of the flow of a winter (T18).
- **The mass error of DHSVM** may be 0.1% of the precipitation or 0.5 mm,
  whichever is more, without the rounding of DHSVM's own sums (decided by the
  maintainer on 2026-12-31). The 0.2 mm of T18 do not fit a run of another
  length. The 0.5 mm are not in issue #76: in ten days without rain the error
  is up to 0.26 mm, and a share of the rain is nothing. They were 1 mm before
  the review. The rounding came later: it grows with the number of cells, so a
  month of Cane Creek was not passed for 1 mm of it, and a DHSVM that loses 1
  mm there was passed (`docs/audit/mass_error_2026_12_31.md`).
- **A fourth word**, "does not apply", stands beside the three of issue #76:
  for a model that the case is not made for.
- **What the parts are of**: issue #76 wants the files that the models read.
  Soil, vegetation, weather and channels are those of the standard case
  instead, and the checksums say whether the files are still the ones that the
  build wrote. DHSVM puts the reaches into classes, so its channels have other
  widths by a few percent, and part 3 says by how much.
- The reports of Camp Branch with AORC and of Chiwawa are in `docs/reports/`,
  and T23 added one of Chiwawa with AORC and a gauge. Those of the two cases
  with the files of stations are for their owner.
- Sums over `Aggregated.Values` or the file of a pixel leave out the last
  line: it is the last step once more (PLAN.md, section 4).
- Result: all of it is met. A reader who had seen neither the work nor the
  answers got `chiwawa.html` alone and could answer 14 of the 18 questions in
  full and 4 in part: the terms of the elevation map, the year of the
  vegetation, the constants from another basin, and how to make it again. The
  report was changed, and another such reader answered all four of these
  rightly. For the last they lacked the commits and how the files were made,
  and the run that has to come first stood behind the commands. That was put
  in, and a third such reader found the answer to that question too. What they
  could not find or understand in part 10 is in the report now. The acceptance
  types what the page says, in empty folders, and gets every file as it was,
  also where the run before was moved since.
- Status: done, `docs/audit/check_report_2026_12_29.md`: PR #78. What its third
  review asked for, and how to make a case again, came with the second part of
  T20 (PR #79). What the last reader and the fourth review asked for came in
  PR #86, and what the second look at that one suggests in PR #89. The mass
  error without the rounding of DHSVM's sums came in PR #100. PR #102 has what
  its review suggested, and the pages made anew. What the review of #102
  suggested came with the new name of the package, and so did the pages, made
  once more.

## M4

**T20 EF5 adapter: precipitation, PET, parameters, control file.** Camp Branch
first, because it is rain-dominated; Chiwawa needs EF5's Snow-17. Issue #74,
confirmed by the maintainer on 2026-12-28; the design is in PLAN.md 2.11. Two
pull requests: rain, then snow. The limits for snow are a comment on the issue,
written before the first run on Chiwawa.
- Accepted when a period with real forcing runs on Camp Branch, and:
  `missingQPE` in `results.json` is 0; the log walks every basin cell; the
  precipitation and the PET total EF5 read equal the input (columns of
  `ts.*.crest.csv`); the log has no `Missing PET file`. Ending normally is not
  enough: EF5 reads a missing file as 0, and `missingQPE` does not count PET.
- One hour of rain at a known time arrives in the right EF5 step; EF5 names a
  file by the end of its interval.
- Before the run: every basin cell has a value in every precipitation and PET
  grid. A grid that covers half of Camp Branch ends with status 0 and half of
  the rain (`PrecipReader.cpp:77-105`; run). A path with a space in the
  control file is refused, for EF5 cannot read it. The folder of the case may
  have one: all paths in the control file are relative (issue #74).
- Ten limits for the first part, with both engines and with parameters of a
  user, are in issue #74: what EF5 reads is what the case says, a second
  program gets the same water balance and interflow, no water is lost.
- **Changed after the first comparison with DHSVM had been seen**: `leaki` and
  `under` are derived together, and the tenth limit was added to test that.
  The reason is a rule of EF5 for cells beside a channel, and the values are
  Darcy's law; no flow went into them (issue #74 and the record).
- **Changed after the review of the first part**, in the second pull request:
  the slope in that law is the one of the DEM. It was EF5's own, with a drop of
  1 m at least from cell to cell, and made gentle hillsides too fast.
- **Changed after the review of the second part**, in the same pull request:
  where a cell does not fall, the way down ends in the first channel cell, at
  its bed. It went on along the river, and the cells beside it were too slow.
  The third limit for snow has an exception now: a cell beyond it passes where
  a second program with numbers of 4 bytes, as EF5 has them, gets EF5's snow
  there to the last digit. Then the difference is rounding, and nothing is
  wrong. No cell of the four cases needed it.
- Flow beside that of DHSVM has no limit: neither model is the truth, and no
  parameter of EF5 is calibrated.
- Result for Camp Branch: all ten are met. From the same case EF5 has 16% more
  flow than DHSVM in the water year 2017, and 17% more in 2016 to 2018 with the
  station file and the soil of the present case.
- Ten more limits for snow, on Chiwawa with both engines and on Camp Branch
  with the weather made 10 degC colder, are in the comment on the issue: as for
  rain, and in every cell and step the water in the snow is that of a second
  program. The first run on Chiwawa missed three of them, for the second
  program took the nearest place of the weather where the case weighs all 13.
  It was mended. The package and the limits stayed as they were.
- Result with snow: all ten are met. **The flow of EF5 with the derived
  parameters is no use on Chiwawa**: 42 to 43% less than DHSVM's, and months
  late. EF5's Snow-17 has another season of the melt than the published one,
  and its interflow stays on the hillsides too long, for its store has no upper
  limit. `forktail build` says both, with the numbers of the case. Even with
  the published season the snow melts later than DHSVM's, much of it because
  the melt factors were those of a dense forest. A calibration is open, first
  of the melt and then of the interflow (PLAN.md, section 7).
- Status: done. `docs/audit/ef5_input_set_2026_12_28.md` for rain,
  `docs/audit/ef5_snow_2026_12_29.md` for snow.

**T21 wader: first EF5 rules.**
- Accepted when: the three silent mistakes of section 3.4 are found.
- wader has three rules at `ca3fdf2`: for the directions of the water, the
  files of the weather and the parameters. What they say of the inputs of T20,
  and of its 21 mistakes, is in `docs/audit/ef5_snow_2026_12_29.md`.

**T22 wflow_sbm, if time is left.** HydroMT-wflow serves as a comparison, run
only.
- Accepted when: the same standard case is read and runs for a period.

## M5

**T23 Chiwawa against USGS 12456500.** Choose complete years within
1991-2013, where the gauge record and the forcing of the case overlap.
- Reported, not a pass condition: nothing is calibrated.
- AORC has these years too, on the terrain of the DEM. From 2016 on it does
  not stand there (`docs/audit/aorc_2026_12_27.md`), so later years are not
  mixed with them. With its 865 stations a year of Chiwawa takes DHSVM about 30
  minutes and the build 0.8 GB of memory, so many years are built and run in
  parts.
- Settled in issue #83 before any flow was compared: the 22 water years 1992 to
  2013, all that the gauge and both weathers have; six runs, AORC and PNNL's
  weather each with the default values and with those of PNNL's example, that
  example as it is, and AORC with GRASS; every measure and every check. Two
  flows of the water year 1992 were known from trials, and the issue names
  them.
- AORC lacks the longwave radiation or a part of the wind there for one to four
  days at a time, four times in these years. The runs fill that with a line
  (`fill_gaps_up_to: 97`), which was also settled before.
- Result: with AORC and every default the flow is 33% too low in the mean of
  the 22 years, 719 mm a year where the gauge has 1,076. The single days have a
  Nash-Sutcliffe efficiency of 0.55, and the mean of the other years on the
  same day has 0.63. PNNL's example is within 1% and has 0.77, for reasons that
  are wrong: it reads its weather three hours late, and its maps of the terrain
  shading (slope, aspect and shadows) lose a tenth of the sunlight. With these
  put right it has 0.50, and without the shading 0.48. C, PNNL's weather with
  the default values, has 0.51, and with the shading 0.53. AORC has 110 mm of
  precipitation a year less there than the newest mean of PRISM and 315 mm less
  than the oldest, and the default conifers probably use too much water.
- Status: done, `docs/audit/chiwawa_gauge_2026_12_30.md`. Two of the nine
  criteria are not met, each by a little, and the record says why. The page of
  the check report with the gauge is `docs/reports/chiwawa_gauge.html`.

**T29 NLDAS-2, a second weather that is downloaded.** With `forcing.form:
nldas2` the build takes the hourly weather of NASA and NOAA since 1979, in cells
of 1/8 degree (`src/forktail/nldas2.py`). AORC stays the choice of `forktail
init`. NASA gives the data to everybody who signs in, so the user makes a token,
and only an environment variable holds it. The maintainer asked for it on
2027-01-01; issue #105 has the choices and the criteria.
- Accepted when: every number in some windows of three basins is the one that
  other code makes from NASA's hourly files; the shortwave keeps below the top of
  the atmosphere and the day is warmest in the afternoon; a second build without a
  network and a token gives the same case, and one with an empty cache says what
  is missing; the token is in no file and in no message; cases with the other
  three forms are the same byte for byte; DHSVM and EF5 run a water year of each
  basin, wader finds nothing that it does not find with AORC, and the balance
  passes.
- `scripts/acceptance/t29_nldas2.py` looks at all of it, and beside it at the
  temperature and the rain of public stations and at AORC.
- Status: `docs/audit/nldas2_2027_01_01.md`.

**T24 Documentation: quick start, adding a model.** `docs/quick_start.md` and
`docs/adding_a_model.md`.
- Accepted when: a new environment gets through the quick start by following
  the text.
- `scripts/acceptance/t24_quick_start.py` takes the commands out of the page,
  types them in a new computer from the first line to the last, and holds what
  comes out beside what the page shows. Every command works and every shown
  line comes out, on Ubuntu 24.04 and 26.04.
- The page on models has a whole small model. `tests/test_docs.py` puts it
  into a copy of the package, runs its tests, builds a case and lets it run.
- `docs/examples/lower_dem.py` repairs a DEM where water would stay, from each
  place down to the first channel. It was tried on 64 basins in 16 regions
  (`scripts/acceptance/t24_landscapes.py`). Every one can be built then with
  pyflwdir, with cells of 30 m and of 10 m, and all but one with GRASS and
  cells of 30 m, where the program says why not. It says where more of the
  water stays than in most hills, by the size of the cells and by the area
  where channels begin.
- What sections 5, 8 and 9 of the quick start say of the precipitation of AORC
  and its gaps, of the warm-up and of the sunlight on slopes has the numbers of
  T23.
- Five figures show how it works, all of them in the README and four in the
  quick start. `scripts/figures/draw.py` draws them from two cases that it
  builds from public data, and reads what they say of a basin from its case.
- Status: `docs/audit/quick_start_2026_12_30.md`.

**T26 The DEM from USGS 3DEP.** In the conterminous United States the boundary
of the basin is enough, and the build downloads the elevations
(`src/forktail/threedep.py`). A DEM of the user can still be given. Issue #93
has the choices and the criteria.
- Accepted when: every kept cell is that of the whole tile, read another way;
  from the boundary alone and the example's settings the build writes the whole
  input of DHSVM for Camp Branch and Cane Creek, wader has no error for it, and
  a year of DHSVM ends with a balance that the report passes; the basins of
  Camp Branch, Cane Creek and the Chiwawa beside those of the DEMs from before;
  a second build without a network, and one with an empty cache and the same
  day, give the same case; a day in the past takes the file of that day, and
  what is not there stops the build; a case with its own DEM is the same byte
  for byte; the 64 basins of T24 from their boundaries; the quick start walked
  on two new systems.
- `scripts/acceptance/t26_survey.py` looks at the maps of USGS, and
  `scripts/acceptance/t26_dem.py` at what the package makes of them.
- Status: `docs/audit/dem_2026_12_31.md`. Its first table says what is met, met
  in part (Cane Creek needs the repair of the quick start; 62 of the 64 basins)
  and missed (the overlap of the Chiwawa, by 0.05 points).

**T30 The precipitation by the monthly totals of PRISM.** On request
(`forcing.monthly_precipitation: prism`, off by default) the hours of a month in
a cell of AORC or of a grid are multiplied by one factor, so that they add up to
the month of PRISM (`src/forktail/prism.py`). The maintainer asked for it on
2027-01-01, with a figure that shows four hourly precipitations: AORC, NLDAS-2,
and both scaled to PRISM.
- Accepted when: without it every file is the same byte for byte; with it
  nothing but the precipitation changes, by one factor for a cell and a month,
  and the basin has the total of PRISM in a whole month, read another way; wader
  finds the same as before, and DHSVM runs with the precipitation of the case;
  14 years of Chiwawa and Camp Branch lie beside rain gauges and, on Chiwawa,
  beside the measured flow; rain gauges that PRISM does not use say whether the
  scaled months are nearer, and what becomes of the steps of AORC in 2016 and
  about 2020.
- `scripts/acceptance/t30_prism.py` does all of it, and
  `scripts/figures/precipitation.py` draws the figure of `docs/precipitation.md`
  and `README.md`.
- Result: all criteria are met. On Chiwawa the total of PRISM goes with the
  measured flow since 2010, and those of AORC and NLDAS-2 are 15% and 29%
  lower. Beside 79 gauges the scaled months of AORC are nearer at most of them
  until 2015, in the West since 2016 and in the North since 2020, and not around
  Atlanta since 2016. The step of AORC in 2016 is half as large. PRISM has steps
  of its own. So it stays off, and the page for users asks for a gauge first.
- Not done: the figure for a basin of the user; a word of the build where the
  gauges of PRISM near the basin change (PLAN.md, section 7).
- Status: `docs/audit/prism_2027_01_01.md`.

**T27 Does the area at which channels begin fit the terrain?** Issue #94. The
check report says whether `routing.channel_area_m2` passes the constant drop
test, and suggests a least area. It changes no value of the user and no default.
The maintainer asked for it on 2026-12-31.
- Accepted when: the numbers are those of TauDEM's DropAnalysis at each of 60
  areas on Camp Branch, Cane Creek and Chiwawa; `report_again.py` gets every
  number of the page again, with the streams found in another way; the standard
  case and the input of the models are the same byte for byte as before; each
  word of the first page stands on a real case.
- `standalone_CA/diagnostics/drop_analysis.py` is no source for it: it takes
  each link between two confluences for a stream. Its result for Camp Branch,
  0.095 km2, is wrong, and so are the documents that had it. They say so now.
- Result: all of it is met. The area of the Camp Branch case passes, which says
  little there. PNNL's area for Chiwawa, 0.405 km2, just fails, |t| 2.09, and
  from 0.5 km2 on every area that was tried passes.
- Beside the streams that the USGS has mapped the test is no good judge. In 14
  of 62 basins, and on Chiwawa, the area that the report suggests gives fewer km
  of channel, and in 6 of the 14 so does the smallest one that passes, which the
  papers take. In dunes and on karst the test has nothing against channels at
  all. So an area that fails is "not done" on the first page and not "not
  passed", as issue #94 had it at first: somebody has to look at a map.
- Status: `docs/audit/constant_drop_2026_12_31.md`.

**T25 Release v0.1.0.** In this order: GitHub, Zenodo, PyPI, and the list of
tools of CSDMS. How a release runs is in [AGENTS.md](../../AGENTS.md).
- The package has had its name, Forktail, since 2027-01-01. Before that it was
  `casewright`, a working name.
- `CITATION.cff`, `CHANGELOG.md`, what PyPI shows and the workflow that uploads
  there are written. The authors are in `CITATION.cff`, and the day is in
  `CHANGELOG.md`.
- Accepted when: authorship and acknowledgments are confirmed, and the
  maintainer says yes; `tests/test_release.py` finds nothing open; the record
  at Zenodo has the title, the authors and the license of `CITATION.cff`; and
  `pip install forktail` gives the command of this version in a new
  environment.

## After v0.1

**T28 Channel heads and drainage density beside the National Hydrography
Dataset.** Issue #96. The drop test knows heights alone. Where streams are
mapped, the channels of a case can be held against them: how far the heads lie
apart, and how many kilometers of channel there are for each km2. The maintainer
asked for it on 2026-12-31.
- NHD is no truth either. Its small streams were drawn by many hands and rules,
  so its density changes at the edges of maps, and it says where a stream was
  drawn and not where a channel begins. The task says first what the comparison
  can show and what not.
- The kilometers for each km2 are in the record of T27 already, for 65 basins.
  Open are the heads, surveys in the field, and whether the report should hold a
  case in the United States against the map by itself.
- The issue was written before the work. It says what a map can show and what
  not, and has first trials: what drains to the places where mapped streams
  begin, and what DHSVM does with other areas on two basins.

**Before the branch for WW-DHSVM is offered.** The record of 2026-09-23
(`docs/audit/cross_engine_comparison_2026_09_23.md`) names a branch of a fork of
WW-DHSVM as the material for a pull request to its authors. The drop analysis in
it takes each link between two confluences for a stream, as the old script here
does, and one of its tests pins 120 cells for Camp Branch. Both are wrong (T27).
They have to be corrected there, or taken out, before anybody opens that pull
request. This is no work on this package, and nothing of that code comes here
(`AGENTS.md`).
