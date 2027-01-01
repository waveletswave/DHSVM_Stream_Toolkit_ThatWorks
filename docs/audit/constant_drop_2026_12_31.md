# The constant drop test of the check report (T27, issue #94), 2026-12-31

`casewright` at the commit of this record, pyflwdir 0.6.0, GRASS 8.3.2, TauDEM
5.3.8 of conda-forge. Scripts: `scripts/acceptance/t27_constant_drop.py`, three
minutes on 4 cores, and `t27_mapped_streams.py`, 40 seconds; their tables are in
`constant_drop_2026_12_31/`. Public data only.

`casewright` is the name that Forktail had until January 1, 2027.

The check report now says whether `routing.channel_area_m2`, the area at which
channels begin, passes the constant drop test of Tarboton, Bras and
Rodriguez-Iturbe (1991), and suggests a least area by a rule of its own. It only
tells. The user's area, the default and what `casewright build` writes are as
before.

- In 3,932 of 4,009 trials the numbers of the package are those of TauDEM, the
  program of the first author of the test. In the other 77 TauDEM makes a
  mistake where four channels meet in one cell.
- **`standalone_CA/diagnostics/drop_analysis.py` does not do this test.** It
  takes every link between two confluences for a stream. Its result for Camp
  Branch, 120 cells or 0.095 km2, is wrong, and so is the sentence that the 60
  cells of the default do not pass.
- The area of the Camp Branch case, 0.048 km2, passes. That says little: with
  its 20 streams of order 1 and 8 of higher orders a difference of more than
  half of the mean drop would have passed as well.
- PNNL's area for Chiwawa, 0.405 km2, just fails: |t| is 2.09. From 0.5 km2 on
  every area that was tried passes.
- **The test is no judge of where streams are.** In 14 of 62 basins the area
  that the report suggests gives fewer km of channel than the USGS has mapped as
  streams. In 6 of these the smallest area that passes does so too, and that is
  the one that the papers and TauDEM take. On Chiwawa both do. And the test has
  nothing against channels in dunes and on karst. So an area that fails is "not
  done" on the first page and not "not passed": somebody has to look at a map of
  the streams.
- The default of 0.05 km2 passes in 17 of these 62 basins. That is no reason
  against it, see below.

## The test

A stream has order 1 from its head on, and one more below the place where two
of the same order meet (Strahler). The streams of a river network tend to drop
about as far in the mean, whatever their order. Where channels are drawn up the
slopes there are many short streams of order 1, and they drop less. The test
holds the mean drop of order 1 against that of all higher orders, with
Student's t and one variance for both groups. |t| below 2 passes (Tarboton and
others 1991, doi:10.1002/hyp.3360050107; Tarboton and Ames 2001,
doi:10.1061/40569(2001)166).

Two things decide the result, and TauDEM has them in the same way:

- **A stream is the whole way of one order**, through every place where a
  smaller one joins it.
- **The stream that leaves the basin does not count.** The outlet cuts it at
  any place, so its drop is not known. The papers do not say this. It is what
  TauDEM does.

How much the second one is worth, and the one variance: of the 858 tests in
`areas.csv` with pyflwdir 40 come out the other way if the last stream counts
down to the outlet, and 43 with two variances (Welch's t). At PNNL's 0.405 km2
on Chiwawa |t| is 2.09, with the last stream 2.06, and with two variances 1.94,
which passes. So "just fails" is all that can be said there (by hand).

## What is wrong in the old script

`old_script.csv`: |t| on the clipped DEM of Camp Branch on which the script was
tried, with the streams of order 1 and of higher orders, and what is left as
one fault after the other is taken away. In each column all faults to the left
of it are mended.

| area, cells | the script | 2. without the line that has no length | 1. whole streams | 3. without the one that leaves the basin | 4. one variance |
|---|---|---|---|---|---|
| 10 | 8.01 (101 and 90) | 7.95 (101 and 89) | 1.48 (101 and 17) | 1.27 (101 and 16) | 1.64 (101 and 16) |
| 20 | 6.11 (42 and 38) | 6.04 (42 and 37) | 0.65 (42 and 9) | 0.54 (42 and 8) | 0.51 (42 and 8) |
| 40 | 4.14 (25 and 23) | 4.04 (25 and 22) | 0.93 (25 and 9) | 1.25 (25 and 8) | 0.92 (25 and 8) |
| 60 | 2.80 (16 and 14) | 2.63 (16 and 13) | 0.55 (16 and 5) | 0.44 (16 and 4) | 0.27 (16 and 4) |
| 90 | 2.02 (10 and 9) | 1.81 (10 and 8) | 0.14 (10 and 4) | 1.10 (10 and 3) | 0.65 (10 and 3) |
| 120 | 1.92 (9 and 8) | 1.71 (9 and 7) | 0.63 (9 and 3) | 0.58 (9 and 2) | 0.42 (9 and 2) |
| 200 | 1.10 (5 and 4) | 0.60 (5 and 3) | 0.60 (5 and 3) | 0.79 (5 and 2) | 0.61 (5 and 2) |

1. **Links for streams.** The links of a stream of a higher order are short
   pieces of it. At 10 cells they drop 25 m in the mean and the streams of
   order 1 drop 93 m, so the script finds that order 1 drops too far. Whole
   streams of higher orders drop further than those of order 1, by no more than
   chance explains, from 10 cells on. This fault alone makes the result.
2. pyflwdir gives a line without length at the outlet, from version 0.5.2 on,
   and the script counts it as a stream that drops 0 m.
3. It counts the stream that the outlet cuts off.
4. It uses Welch's t, with two variances. The papers and TauDEM use one.
5. It takes the first of three areas in a row that pass. That rule is its own.

The fault that was found on 2026-09-23, orders that were kept from one area to
the next, was a real one and stays mended. But the table that was called
corrected then is wrong as well, and so is what was taken from it: 120 cells or
0.095 km2 as the objective of Camp Branch, and the areas for Arrowwood in the
guide of the earlier pipeline. The sweeps of the comparison with WW-DHSVM were
made with a port of the same method. It is in the branch that was meant for a
pull request to WW-DHSVM, with a test that pins the 120 cells, and both have to
be corrected before that branch is offered (`docs/plan/TASKS.md`). These
documents now say so where the numbers stand: the README, `stream_threshold.md`,
`validation_log.md` and `NEW_WATERSHED_GUIDE.md` in `standalone_CA/docs/`, the
two records of 2026-09-23, and the record of the quick start. The script has a
warning at its head and is otherwise as it was, with its test, for the record of
what was done. No result of a model rests on it: both basins have always had 60
cells.

## Beside TauDEM

`taudem.csv`. TauDEM got the flow directions and the elevation of each case.
`aread8` and `dropanalysis` ran on them, for 60 areas from 5 to 500 cells. It
leaves out the areas at which a group has fewer than two streams.

| cases | areas | with another number of streams | means apart by at most, m | t apart by at most |
|---|---|---|---|---|
| Camp Branch, pyflwdir | 54 | 0 | 0.00003 | 0.000008 |
| Camp Branch, GRASS | 55 | 0 | 0.00002 | 0.000003 |
| Cane Creek, pyflwdir | 60 | 0 | 0.000004 | 0.00002 |
| Chiwawa, pyflwdir | 60 | 0 | 0.0002 | 0.00003 |
| Chiwawa, GRASS | 60 | 0 | 0.0002 | 0.00003 |
| 62 basins of 25 to 60 km2, pyflwdir | 3,720 | 77 in 23 basins | 0.0001 | 0.00007 |

At each of the 77 areas there is a cell in which four channels meet, two of one
order and two of the next higher one. The order goes up there, because two of
the highest order meet. TauDEM does not raise it if it comes upon the two lower
ones first on its way round the cell. The script finds from the flow directions
alone where that happens. These are the 77 areas, no more and no less, and
TauDEM has one to four streams of a higher order too few there. A drawing of 12
cells shows it: two streams of order 2 end in it. TauDEM finds both in its
mirror image, and not in the drawing itself (by hand;
`test_two_pairs_that_meet_in_one_cell`). `streamnet`, another program of TauDEM,
gives the stream below that cell order 3 in both (by hand).

The first trials used TauDEM's whole chain too, from the DEM of Camp Branch on
(`pitremove`, `d8flowdir`, `aread8`, `dropanalysis`). The numbers were the same
(by hand).

## What the report says of known cases

`basins.csv`, its first rows, and `areas.csv`.

| case | area, km2 | streams of order 1, of higher orders | their mean drop, m | \|t\| | word on the first page | suggested, km2 |
|---|---|---|---|---|---|---|
| Camp Branch, pyflwdir | 0.048 | 20 and 8 | 77 and 113 | 1.40 | passed, which says little | 0.01 or more, but 0.02 fails |
| Camp Branch, GRASS | 0.048 | 13 and 2 | | | not done, too few streams | no other area can be tried |
| Cane Creek, pyflwdir | 0.1 | 55 and 15 | 7 and 13 | 3.51 | not done, it does not pass | more than 0.2 |
| Chiwawa, pyflwdir | 0.405 | 257 and 61 | 228 and 292 | 2.09 | not done, it does not pass | 0.5 or more |
| Chiwawa, GRASS | 0.405 | 181 and 49 | 289 and 272 | 0.51 | passed | no other area can be tried |
| Chiwawa, pyflwdir, another area | 0.5 | 213 and 55 | 236 and 270 | 1.04 | passed | |

These cases have DEMs of their own: that of `tests/fixtures/camp_branch`, for
Cane Creek the 3DEP of 1 arc-second, which the quick start fetched by hand at
that time, and PNNL's. With the elevations that a build fetches by itself
(`dem.map: 3dep`, as of 2026-12-18, `dem_2026_12_31.md`) and with pyflwdir the
first page has the same words (by hand):

| case | area, km2 | streams of order 1, of higher orders | their mean drop, m | \|t\| | suggested, km2 |
|---|---|---|---|---|---|
| Camp Branch | 0.05 | 18 and 9 | 87.4 and 87.5 | 0.01 | 0.01 or more |
| Cane Creek | 0.1 | 58 and 15 | 7 and 13 | 4.17 | more than 0.2 |
| Chiwawa | 0.405 | 274 and 67 | 205 and 270 | 2.33 | 0.7 or more |

On the Chiwawa 0.5 km2 just fails there, with 2.01, so the suggestion is 0.7 and
not 0.5 km2: it depends on the map of the elevations too. Cane Creek has 2.04 km
of channels for each km2 with that DEM, and 1.45 with 0.2 km2. The quick start
has these two.

## In 62 basins

The largest basins of at most 60 km2, four at most, in each of 17 squares of 0.3
degrees, around the 16 places of `t24_landscapes.py` and around Camp Branch,
with cells of 30 m and pyflwdir (`basins.csv`, `areas.csv`). They have 25 to 60
km2. The edge of the square cuts none of them. The first run of this study took
the 64 basins of the quick start and four around Camp Branch, and in 42 of these
68 the edge had cut off a part; the numbers here are of the second run.

| channels begin at, km2 | passes in, of 58 | of the 4 around Camp Branch |
|---|---|---|
| 0.05, the default | 17 | 0 |
| 0.1 | 32 | 0 |
| 0.2 | 39 | 2 |
| 0.3 | 42 | 4 |

The least area that the report suggests for the 58 is 0.10 km2 in the median and
0.03 to 0.46 in 8 of 10. In five, two of them in Georgia and one each in Nevada,
North Dakota and Colorado, no area up to the last one that was tried does better
than failing. In 6 of the 16 landscapes 0.05 km2 passes in no basin. Where a
basin fails, the streams of higher orders drop further than those of order 1, by
71% in the median and by 29 to 117% in 8 of 10 such tests. In the dunes of
Nebraska it is the other way round: with 0.05 km2 the streams of order 1 drop
further.

**With other cells it is about the same area** (`cells.csv`, 19 basins in six of
the squares). With cells of 10, 30 and 90 m the least area is 0.20, 0.20 and
0.30 km2 in the median. In 14 basins there is one with each size, and in 11 of
these the largest is at most twice the smallest. So the test does not
show what the cells can still resolve.

## Beside the mapped streams

`mapped.csv`. The test knows heights alone. Here the area that the report
suggests by it is held against a map: the streams of the National Hydrography
Dataset (NHD) High Resolution of the USGS, with their way through lakes and wide
rivers and without ditches and pipes. Beside it is the smallest area that
passes, which the papers and TauDEM take. The USGS has not updated the NHD since
October 2023, but it can still be fetched.

| case | mapped, km for each km2 | the area that gives as many km of channel, km2 | the area of the case, and its km for each km2 | what the report suggests, and its km for each km2 | the smallest that passes, and its km for each km2 |
|---|---|---|---|---|---|
| Camp Branch | 1.31 | 0.20 | 0.048: 2.73 | 0.01 or more: 6.66 | 0.01: 6.66 |
| Cane Creek | 1.70 | 0.14 | 0.1: 2.01 | more than 0.2: 1.43 with 0.2 | 0.15: 1.68 |
| Chiwawa | 1.62 | 0.17 | 0.405: 0.98 | 0.5 or more: 0.89 | 0.5: 0.89 |

On Chiwawa the test and the map say the opposite. The test asks for fewer
channels than PNNL's 0.405 km2 gives, and the map has two thirds more streams
than these. 28% of the mapped streams there have no channel within two cells.
On Cane Creek the 0.1 km2 of the quick start gives a little more than is mapped,
and what the report suggests would give less.

**On Chiwawa this comes from the south alone.** One of the map's sheets ends at
48 degrees north, in the middle of the basin (by hand):

| km for each km2 | north of 48 degrees, 210 km2 | south of it, 236 km2 |
|---|---|---|
| mapped | 0.78 | 2.37 |
| mapped, copy of 2012 | 0.78 | 1.40 |
| channels from 0.405 km2 on | 0.89 | 1.06 |
| channels from 0.5 km2 on | 0.80 | 0.97 |

North of it PNNL's area gives more km than are mapped.

The 62 basins, as 10 / 50 / 90%:

| | basins | mapped, km for each km2 | the area that gives as many km, km2 | with 0.05 km2, km for each km2 | fewer km than mapped with what the report suggests, in | and with the smallest that passes, in |
|---|---|---|---|---|---|---|
| hills and mountains | 24 | 1.03 / 1.58 / 2.42 | 0.08 / 0.16 / 0.44 | 2.59 / 2.97 / 3.75 | 9 | 2 |
| around Camp Branch | 4 | 1.34 / 1.37 / 1.46 | 0.20 / 0.21 / 0.22 | 2.69 / 2.78 / 2.90 | 2 | 2 |
| plains, dunes, lakes and karst | 34 | 0.03 / 0.57 / 1.29 | 0.32 / 1.47 / 45.5 | 2.98 / 3.36 / 4.13 | 3 | 2 |

- **What the test gives does not follow the streams.** The least area that the
  report suggests and the one that gives as many km as are mapped have a rank
  correlation of -0.33 in the hills and -0.31 on the other land, in the basins
  that have one. With the smallest area that passes it is 0.12 and -0.37.
- **It can ask for too large an area.** In 14 of the 62 basins the area that the
  report suggests gives fewer km than are mapped, 65% of them in the median. In
  two basins of the Sierra Nevada it gives 20 and 33%, and 74 and 60% of the
  mapped streams have no channel within two cells. More than half of the streams
  there are mapped as ephemeral. Without all ephemeral ones it is 13 basins.
- **How often hangs on the rule.** The smallest area that passes is never larger
  than what the report suggests. It gives fewer km than are mapped in 6 of these
  14: two around Camp Branch and one each on the coastal plain of North
  Carolina, in the Mississippi delta, in the Sierra Nevada and near Vail.
- **These are not 62 independent trials.** The 14 lie in 6 of the 17 squares:
  four near Vail in Colorado, three in the Piedmont of Georgia, two each around
  Camp Branch, in the delta and in the Sierra Nevada, and one on the coastal
  plain.
- **It has nothing against channels where there are hardly any streams.** In 15
  basins less than 0.5 km are mapped for each km2: in dunes, on karst, between
  lakes and potholes and in one of Iowa. What the report suggests there gives
  1.1 to 17 km, and the smallest area that passes 1.4 to 22.

What others found (reported) goes with this. A constant area is "more
appropriate for depicting the hillslope/valley transition than for identifying
channel heads" (Montgomery and Foufoula-Georgiou 1993,
doi:10.1029/93WR02463, abstract). So what comes out of the test may say more
about where slopes turn into valleys than about where channels begin.

**A map is no truth either, and it errs mostly to one side.** Below 253 surveyed
channel heads between the coastal plain and the Appalachians the NHD has 55% of
the cells with a stream, and 13% as many where there is none (Elmore and others
2013, doi:10.1371/journal.pone.0074819, from PubMed Central). In North Carolina
the maps have 54% fewer km than the field in the southwestern mountains, 25%
fewer in the Piedmont and 31% more on the coastal plain (Colson and others 2008,
National Wetlands Newsletter 30(3)). So streams on the map that a case does not
have speak against its area. Channels that the map does not have say less. And
the map is uneven. On Chiwawa it has 1.6 km for each km2 just south of 48
degrees north, where one of its sheets ends, and 0.7 just north of it, in bands
1.4 km wide (by hand).

**It changes with time too.** The copy of 2012 that NHDPlus High Resolution
keeps has 1.11 km for each km2 on Chiwawa and not 1.62, because half of the
lines of today were drawn or changed from 2018 to 2023: 370 of 559 km south of
48 degrees and 13 of 164 km north of it. That is still 13% more than PNNL's area
gives. On Camp Branch, around it and on Cane Creek the two copies have the same
(by hand).

**This is no reason against the default.** With 0.05 km2 there are more km of
channel than mapped streams in 59 of the 62 basins, 1.7 times as many in the
median of the hills and twice as many around Camp Branch. The field had twice as
many as the maps in these mountains too (Colson and others). At Coweeta channels
begin at 0.004 to 0.009 km2 (Jensen and others 2017, doi:10.1002/hyp.11259,
abstract), and streams of the southern Appalachians have water all year from
0.045 to 0.13 km2 on (Rivenbark and Jackson 2004, JAWRA 40(3), 639-646,
abstract). So 0.05 km2 fits what is known of the land around Camp Branch. For
other land it has to be looked at, as the report says.

So the report says of an area that fails what the test finds and which one it
suggests, but "not done" on the first page, as of anything of which somebody has
to say whether it is a mistake, and part 3 asks for a look at a map. The first
version of this change said "not passed" there.

## A small basin says little

With few streams only a large difference shows, so a small basin passes where a
large one of the same land fails. In 36 of the 62 basins |t| is 3 or more at
0.05 km2. Basins inside these 36, at the same 0.05 km2 (`small_basins.csv`):

| size, km2 | basins | with five streams in each group | of these pass |
|---|---|---|---|
| 2 to 4 | 270 | 101 | 83, or 82% |
| 8 to 16 | 73 | 73 | 30, or 41% |

At all areas at which |t| of the whole basin is 3 or more, by the number of
streams of higher orders in the small one:

| streams of higher orders | 5 to 9 | 10 to 19 | 20 to 29 | 30 to 49 | 50 to 99 | 100 or more |
|---|---|---|---|---|---|---|
| the small basin passes | 67% | 56% | 46% | 32% | 27% | 14% |
| of so many tests | 522 | 767 | 466 | 563 | 412 | 238 |

**What is suggested for a small basin is smaller too.** In all 62 the least area
for a basin of 2 to 4 km2 is, in the median, 10% of that of the whole around it,
and for one of 8 to 16 km2 half of it. The page says this.

Camp Branch is such a basin. The four larger ones around it, 37 to 59 km2, all
fail with 0.05 km2, with |t| from 4.4 to 6.4, and their least areas are 0.15,
0.2, 0.3 and 0.3 km2.

The page says of a pass that it says little where chance alone explains a
difference of more than half of the mean drop of order 1. That hangs on how many
streams there are, and on how much their drops differ. Of the 17 basins that
pass at 0.05 km2 it is so in four, and these have many streams: one on karst in
Kentucky with 296 of order 1 and 41 of higher orders, and three between the
lakes of Minnesota with 148 to 190 and 41 to 50.

## How the report comes to its suggestion

- **The areas**: 1, 1.5, 2, 3, 5 and 7 times each power of ten, from five cells
  on, as long as each of the two groups has five streams. Five are our choice:
  TauDEM gives a t from two on. The groups keep five streams for a while beyond
  the last of these areas, up to 0.067 km2 on Camp Branch, 0.25 on Cane Creek
  and 4.7 on Chiwawa, and in the 62 basins 1 to 43% further, 22% in the median
  (by hand).
- **The least one is a rule of this package**: the place that parts best those
  that fail from those that pass, with the fewest on the wrong side, and of
  equally good ones the largest. In 36 of the 62 basins none is on the wrong
  side, in 18 one, in 8 two to four.
- **The papers and TauDEM take the smallest area that passes**: "the smallest
  support area for which the constant drop property is not rejected" (Tarboton
  and others 1991, page 90). In 18 of the 62 basins that is another one. In 15
  of them the report suggests 2 to 100 times as much, 6.7 times in the median,
  and in 3 it says that no area that was tried is large enough. In 2 more none
  passes at all. The smallest one passes alone among others that fail in 12 of
  the 18, and in 6 two or three in a row pass before the next one fails.
- **Why not theirs?** These first passes can be very low, by chance. In
  `sierra_ca_1` and `vail_co_1` it is 0.005 km2, which gives 16 and 19 km of
  channel for each km2. What speaks for theirs is that it is the one in the
  literature, and that it asks for too large an area less often, see above. So
  the page says that the rule is one of the report, and gives the other area
  beside it.
- **Both hang on the areas that are tried.** With twelve rows of areas, each
  shifted by a twelfth of a step, the largest result for a basin is 1.7 times
  the smallest in the median with the rule of the report, and 1.5 times with
  that of the papers, in the 54 and 56 basins that have one in each row. A step
  is 1.5. On Camp Branch TauDEM names 14, 15 or 20 cells, depending on the areas
  (all by hand).
- **No upper end.** The test finds nothing against a network that is too coarse.
- **The surface** is the one that the flow directions follow, with the pits
  filled. With the elevation of the source t is another one by 0.025 in the
  median of 828 tests, and the verdict in 15. The largest differences, up to
  4.7, are in the karst of Kentucky.
- **Nothing with GRASS.** GRASS begins a channel by an accumulation of its own,
  which spreads what a cell drains over several lower ones, and the case does
  not keep it. The area along the flow directions is no stand-in (`grass.csv`):
  on Chiwawa the channels that GRASS draws pass from 0.3 km2 on, and those by
  that area from 0.5. So with GRASS the report tests the channels of the case
  and suggests no area.

## Nothing else changes

Camp Branch with the weather of AORC, for DHSVM and EF5, and Chiwawa, each with
both engines, were built with `main` at `9ccce7b` and with this code (by hand).
All files of the input of the models are the same byte for byte: 17,562 files
for each case of Camp Branch and 33 for each of Chiwawa, all but three. These
have the time and the place of the build: `build.txt` names the folder that was
written to, `manifest.json` the commit and the time, and `network.gpkg` the
time in `last_change`; its other 22 tables are the same.

## The report and the second program

`t19_report.py` with Camp Branch (the weather of AORC) and Chiwawa, each with
both engines, on 2026-12-31: from the builds on at `a493345`, in 22 minutes, and
the reports of the same runs again (`--look`) when their words had changed, the
last time with the code of `fd1f5c3`, which has the present ones and `main` with
#100. All criteria are met each time. The numbers of the last time:

| case | passed | not passed | not done | numbers that the second program found again | of these new |
|---|---|---|---|---|---|
| Camp Branch, pyflwdir | 27 | 0 | 1 | 1,414 | 77 |
| Camp Branch, GRASS | 26 | 0 | 2 | 1,342 | 19 |
| Chiwawa, pyflwdir | 22 | 1 | 2 | 1,890 | 106 |
| Chiwawa, GRASS | 23 | 1 | 1 | 1,835 | 22 |

- `report_again.py` shares no code with the package. It takes the streams of
  order 1 out of the network, then those that are of order 1 in what is left,
  and so on. No number of these pages is another one by it, and none of 16 runs
  of 1 to 30 days.
- The flows of Chiwawa, the mass errors of the short runs, and what the page
  says of 32 deliberate mistakes are those of the last run
  ([check_report_2026_12_29.md](check_report_2026_12_29.md)).
- A page is one file without a script, of 336 kB at most. It has 23 to 27
  pages on paper, one or two more than before, and nothing is cut there.
- In how many of the 62 basins each of the two areas gives fewer km than are
  mapped, and what a small basin gets, stands on every page. The second program
  and two tests count it anew in `mapped.csv` and `small_basins.csv`.

By hand: the second program beside the new line, text and table alone, for cases
that no model has run. These are Camp Branch with six areas and with GRASS, Cane
Creek with four and with GRASS, Chiwawa with both engines, and the 62 basins;
and all of them that have pyflwdir with every area that is tried, those between
two of them, one below and four beyond them. In these 2,232 cases 220,090 cells
and 11,157 sentences are the same, and so are those of 4,000 made-up results.
Every one of the words comes up in them. Nine mistakes were put into the package
one by one before that, among them links for streams, the stream that leaves the
basin, and Welch's t. It saw eight. The ninth, areas from four cells on in place
of five, changes nothing in these cases, and a test has it.

Small changes in the new code of the package, 297, one at a time (by hand): the
tests missed 96 at first. They notice 33 of these now. Of the rest 51 move a
label or a line of the chart, and 12 change nothing that can come up. The review
of #95 made 37 more, and the tests missed one that counts, another place for the
dashed line in the chart. They have it now. Of 45 in what changed after that
review they notice every one.

## What the review of #95 changed

It counted 925 tests of these cases again with a program of its own and got the
same streams and the same t. But three sentences of the page were not true,
though each number in them was right:

- "above X km2 one of the two groups has fewer than 5 streams". X was the
  largest area that had been tried, and the groups keep five streams for a while
  beyond it. With 0.06 km2 the page of Camp Branch would have contradicted
  itself. Now X is only the largest area of the table that leaves so many.
- "which are few", of the streams with which an area passes. It stood beside 296
  and 41 streams too. Now the page says that such a pass says little, and why.
- "The test suggests". It is the report that suggests, by its own rule, and the
  papers would name another area in 18 of the 62 basins. Now the page says so
  and names both.

The second program has the sentences of the page in it, so it holds their
numbers against its own and cannot see that a sentence is wrong. One test of the
package now reads these sentences and counts what they claim in the table below
which they stand (`test_the_words_hold_for_the_table`).

## What this does not show

- What the area is worth for the flow. Issue #96 has first runs of DHSVM with
  other areas, one year on two basins.
- Where channels begin. Neither the test nor the map says it, and nobody was in
  the field. How far the heads of a case lie from mapped ones is T28, with first
  numbers in the same issue.
- Whether the map is right in these basins.
