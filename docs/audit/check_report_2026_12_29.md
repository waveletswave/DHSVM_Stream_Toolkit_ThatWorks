# The check report (T19), 2026-12-29

DHSVM-PNNL `e6f333d`, EF5 `chrimerss/EF5@ac5b513`, wader `94c5b3c` with 40
rules, pyflwdir 0.6.0, GRASS 8.3.2, Chromium 159. Scripts in
`scripts/acceptance/`: `t19_report.py`, and `report_again.py`, the second
program. Tables in `check_report_2026_12_29/`. Issue #76; the design is in
PLAN.md 2.12.

`casewright report` writes one page for a case: what it is, what of it is in
order, what is not, and what nobody has looked at, and then ten parts with its
maps, flows, sources and parameters. It was tried on four cases, each with both
routing engines, and each in its second run, from the states at the end of the
first:

| | case | models | its flow stands beside |
|---|---|---|---|
| A | Camp Branch, 3.4 km2, the water year 2017 with the weather of AORC | DHSVM, EF5 | nothing |
| B | Chiwawa, 446 km2, October 1970 to September 1971 with PNNL's weather and values | DHSVM | PNNL's case without the snow of its first state, and that with it |
| C | Camp Branch with the file of a station, as in T18 | DHSVM | the present case |
| D | Arrowwood, likewise | DHSVM | the present case |

The reports of A and B are in `docs/reports/`. The files of C and D are not
public. Their reports went to the owner of the files, and so did what their
first pages say. The tables here have no rain and no flow of them, only by how
many percent the flow differs, as in T18.

## The criteria: eight of nine are met, and the ninth in part

(`reports.csv`; pyflwdir / GRASS)

| | limit | A | B | C | D |
|---|---|---|---|---|---|
| 1. size of the file, kB | 2,000 | 121 / 120 | 307 / 293 | 131 / 130 | 124 / 125 |
| 1. scripts, and files that it loads | 0 | 0 | 0 | 0 | 0 |
| 1. bytes that differ in a second call | 0 | 0 | 0 | 0 | 0 |
| 3. cells of the tables that were made again; numbers in them | all | 1,277; 1,182 / 1,178 | 1,262 / 1,285; 1,517 / 1,549 | 1,201; 1,024 | 1,201; 1,023 |
| 3. of these another one | 0 | 0 | 0 | 0 | 0 |
| 4. rows of flow, and numbers in each, as in T18 | all | none | 16 of 16; 5 of 5 | 8 of 8; 8 of 8 | 8 of 8; 8 of 8 |
| 6. constants of DHSVM that the build says are PNNL's, and that are | the same | 13, the same | 14, the same | 12, the same | 12, the same |
| 7. lines that the build printed, and that `build.txt` has | the same | 52, the same | 39 / 42, the same | 29, the same | 29, the same |
| 9. sheets of A4, of Letter | | 19; 21 | 20; 22 | 17; 19 | 17; 19 |
| 9. what is wider or higher than a page, or cut | none | none | none | none | none |

2\. Each of the eight has the eleven parts. What is not there is named. For A
that is a flow to compare with, not done; for the others it is EF5, which does
not apply, because these cases are not made for it.

4\. All 32 rows of flow are those of T18's record, `flow_change.csv`, number by
number as printed there, 208 in all (`flows.csv`).

5\. Twenty-seven mistakes were made on purpose, the ten kinds of the issue
among them, and the first page tells each of them (below).

8\. **In part.** The reviewer of the pull request got
`docs/reports/chiwawa.html` before the code. They found the answers to all 18
questions in it, but had read them in this record before, so it was not a blind
test. They wrote down ten places that are hard to understand or easy to
misread, and nine of them are changed. The tenth, a figure of the snow, is left
for a later task. The questions were set in issue #76, before the report was
written, and are repeated below. A reader who has seen neither the answers nor
the work is still to be found.

## What was changed in the specification

**The mass error.** Issue #76 allows DHSVM's mass error 0.1% of the
precipitation. The code allows 0.1% **or 0.5 mm, whichever is more**. The first
case of ten days that was made for the mistakes showed why: the error is
DHSVM's rounding (`end_to_end_2026_12_28.md`), it is there without rain too,
and then a share says nothing. So eight short runs were made on each of two
basins, over the days with the least and with the most precipitation
(`short_runs.csv`):

| | days | start | precipitation, mm | error, mm | share, % |
|---|---|---|---|---|---|
| Camp Branch, the least | 1 | cold | 0.000 | -0.035 |  |
| Camp Branch, the least | 10 | cold | 0.000 | -0.019 |  |
| Camp Branch, the least | 10 | a state | 0.000 | +0.002 |  |
| Camp Branch, the least | 30 | cold | 0.167 | -0.025 | 14.970 |
| Camp Branch, the least | 30 | a state | 0.167 | +0.009 | 5.389 |
| Camp Branch, the most | 1 | cold | 3.705 | -0.029 | 0.783 |
| Camp Branch, the most | 10 | cold | 117.585 | -0.022 | 0.019 |
| Camp Branch, the most | 10 | a state | 117.585 | +0.008 | 0.007 |
| Chiwawa, the least | 1 | cold | 0.000 | +0.009 |  |
| Chiwawa, the least | 10 | cold | 0.000 | +0.257 |  |
| Chiwawa, the least | 10 | a state | 0.000 | +0.124 |  |
| Chiwawa, the least | 30 | cold | 1.486 | +0.185 | 12.450 |
| Chiwawa, the least | 30 | a state | 1.486 | +0.096 | 6.460 |
| Chiwawa, the most | 1 | cold | 10.497 | +0.023 | 0.219 |
| Chiwawa, the most | 10 | cold | 156.235 | +0.107 | 0.068 |
| Chiwawa, the most | 10 | a state | 156.235 | +0.017 | 0.011 |

The largest error is 0.26 mm. With the share alone, 12 of the 16 would be
called not passed, and nothing is wrong with them. They pass only because of
the 0.5 mm, and their pages say so. A run in which water is lost by a mistake
is far beyond both: a tenth of the rain of ten wet days is 4.7 mm. The 43 runs
of T18 have at most 0.44 mm in one to three years, so none of the runs on
record is above 0.5 mm. At first the code allowed 1 mm. The review found that
too much for a short run, and it was.

**A fourth word.** Criterion 2 calls what cannot be there, such as EF5 in B,
not done. The page says now that it *does not apply*. "Not done" stays for what
somebody could still do.

**The input beside the build.** The issue wants no check of its own for the
finished input, and none judges a number of it. But the review changed the
input of DHSVM by hand after the build, and the first page stayed in order
while the parameters that it printed were not those of the run. So the build
writes the checksum of every file that it gives to a model into `build.sha256`,
and the report compares them. It also compares the time of the run with that of
the configuration, and what DHSVM got as precipitation with what the case has,
spread over the cells as DHSVM does it: a station lies on the middle of its
cell, and its weight has one byte. In a year or more the two differ by 0.0012%
at most, and in 1 to 30 days by less than 0.001 mm, for DHSVM adds up in
numbers of 4 bytes. 0.1% or 0.05 mm are allowed, whichever is more. The sum of
the months in part 4 is another one, by 0.16 mm in the report of A and 0.29 mm
in that of B: there the stations lie where they are, and nothing changes with
the elevation. Part 6 says so.

**What wader is known to find** is listed with wader's own words (`says`). The
number of the rule and how many places it finds do not tell one mistake from
another.

## Twenty-seven mistakes

Twenty-five are made in copies of the same case: Camp Branch, ten wet days from
2017-04-01 05:00 UTC on, for DHSVM and EF5, in which everything is in order
before. One is made on ten wet days of Chiwawa, where wader has findings that
are known, and one on the year of Chiwawa. The page then says (`mistakes.csv`,
which has the other checks too that change with a mistake):

| mistake | what the first page says |
|---|---|
| The files that DHSVM reads get twice the precipitation, before wader is asked and DHSVM runs. | DHSVM got the precipitation of the case: **not passed**, 93.46 mm, and the case has 46.73 mm |
| The soils get ten times the lateral conductivity in the input file of DHSVM, before wader is asked and DHSVM runs. | The input of DHSVM is the one that the build wrote: **not passed**, 1 of its 23 files is changed: INPUT |
| The control file of EF5 gets twice the evapotranspiration, before EF5 runs. | The input of EF5 is the one that the build wrote: **not passed**, 1 of its 492 files is changed: control.txt |
| A constant is changed by hand after the run, and the file keeps its time, as it does with cp -p. | The input of DHSVM is the one that the build wrote: **not passed**, 1 of its 23 files is changed: INPUT |
| A file of the weather of DHSVM is removed after the run. | The input of DHSVM is the one that the build wrote: **not passed**, none of its 23 files is changed; 1 is missing: forcing/cell_0_1.txt |
| A constant is changed by hand after the run. | DHSVM has read the input that is there now: **not passed**, 1 file newer, such as INPUT |
| EF5 was not started. | EF5 came to its end: **not done**, EF5 has not run |
| DHSVM is killed on its way. | DHSVM came to its end: **not passed**, 15 of 240 steps |
| The input file of DHSVM asks for three days less, before wader is asked and DHSVM runs. | DHSVM came to its end: **not passed**, 168 of 240 steps, for its input asks for 168 |
| A tenth of the precipitation is missing. DHSVM made no such error here; the number is changed in its file. | The mass error of DHSVM: **not passed**, 10.000%, 4.67 mm of 47 mm; its lines do not add up: Mass Error (mm) is 4.673 mm, and its parts come to -0.029 mm |
| 999 mm flow into the channels by the balance of DHSVM, more than leaves by it. The number is changed in its file. | The mass error of DHSVM: **not passed**, 0.060%, 0.03 mm of 47 mm; its lines do not add up: Total Outflow is 17.314 mm, and its parts come to 1,016.066 mm |
| Less than no water leaves DHSVM in its last step. The number is changed in its file. | The flow of DHSVM: **not passed**, below 0 in 1 step |
| The flow of EF5 is 0 in every step. The numbers are changed in its file. | The flow of EF5: **not done**, 0 at the outlet in every step. That can be right in dry weather after a cold start; else water is lost |
| Nobody asked wader. | Errors in the input of DHSVM that nobody expected: **not done**, there is no file wader.json |
| wader was asked about the same input in another folder. | Errors in the input of DHSVM that nobody expected: **not done**, wader was asked about another folder |
| wader was asked for one of its rules alone. | Errors in the input of DHSVM that nobody expected: **not done**, none in 1 rule, and the answer lacks 39 of the 40 that this report knows, such as DHSVM-CFG-001 |
| The answer of wader has no rule. | Errors in the input of DHSVM that nobody expected: **not done**, none in 0 rules, and the answer lacks 40 of the 40 that this report knows, such as DHSVM-CFG-001 |
| The meridian of DHSVM's clock is that of Greenwich, and wader is asked about it before the run. | Errors in the input of DHSVM that nobody expected: **not passed**, 1 error of DHSVM-CFG-001 |
| The configuration lists what wader does not find here. | The known findings of wader are unchanged: **not passed**, not as listed: DHSVM-NET-014 |
| A file of the folder precip is gone, and EF5 runs. | EF5 found the precipitation of every step: **not passed**, it took 1 step for dry |
| A file of the folder pet is gone, and EF5 runs. | The log of EF5: **not passed**, 1 step without a PET file, read as zeros |
| Nobody kept the log of EF5. | The log of EF5: **not done**, nobody kept it as ef5.log. Files other than those of the precipitation that EF5 did not find are named there alone |
| The flow to compare with ends on the eighth day. | The volume of the flow of DHSVM beside the run before, the outlet (3.39 km²): **not done**, largest difference 0.00%, in 49 of 120 steps; daily NSE 1.0000 |
| There is no flow to compare with. | The flow beside another run or a gauge: **not done**, the configuration names none to compare with, report.flows |
| The configuration was changed after the build. | The configuration is the one of the build: **not passed**, 1 key changed: channels.manning_n |
| The meridian of DHSVM's clock is that of Greenwich, and wader is asked about it before the run. (Chiwawa, ten days) | The known findings of wader are unchanged: **not passed**, not as listed: DHSVM-CFG-001 |
| The flow to compare with is moved by 30 days from April to September, and as much water runs off as before. (Chiwawa, the year) | The volume of the flow of DHSVM beside PNNL's case without the snow of its first state, the outlet (445.95 km²): **passed**, largest difference +0.05%; daily NSE -0.3022 |

The last one is passed, because the limit holds for volumes, and the volume is
right. The efficiency of the daily flow beside it is what tells it: it was
0.9998 before.

Fourteen of them were there from the start. Twelve are mistakes that the review
of the pull request made and that the first page did not tell then: the
precipitation, the conductivity, the constant with the old time of its file,
the file of the weather, the three days less, the three numbers that cannot be,
the two answers of wader that lack rules, and the two on Chiwawa. One was added
beside them, the control file of EF5.

## The second program

`report_again.py` reads the page as a browser would and the files of the models
with readers of its own. It imports nothing of the package. It computes each
number of each table again and compares what is printed: the areas and the
reaches, the classes, the months of the weather, the sunlight, the water
balance, the flows, the constants, the parameters and the options. A cell of
text, such as a source or a unit, has to be the same too. So it makes the
checks of the first page again as well, with their words: the checksums of the
input, what DHSVM got as precipitation, the lines of its balance, the rules of
wader. It does the same for the reports of the sixteen short runs, which lack
much of what a year has, such as a winter or any precipitation: 932 to 1,278
numbers in each, and none is another (`short_runs.csv`).

It found two faults of the report, which are mended: names of sources were cut
short, and places with equally many cells came in an order that was not fixed.
Four times the fault was in the program itself: where a source of a station
stands, that order, the name of a place where there is only one, and the sun.
For the last it follows the sun in steps of a minute, and the package
integrates over the interval. A record that lies very near to the limit can
then fall on one side here and on the other there. So the program takes a share
of the records for the same if it is right for a sun that is 0.1% weaker or
stronger. Both programs are by the same hand; what they share is the reading of
the models' files.

## The tests

2,009 tests pass with Python 3.12 and with 3.11, and none is skipped. 491 of
them came with this task.

To see whether the tests would notice a fault, 385 small changes were made in
the new code, one at a time: a limit moved, a sign turned, a line left out, a
word swapped. The first tests did not notice 87 of them. One of these makes no
difference to the command, two were in lines that are gone, and each of the
others has a test now. Another 200 were made in what changed after the review.
The tests did not notice 19 of these at first. Two were in lines that are gone,
one showed a fault of the command, and all others have a test now.

Three cases were found in which the command stopped with an error of Python and
wrote no page. A model that has just begun has files that are there and still
empty, because both models write in blocks; the page now says "0 of 8,760
steps". A line of `INPUT` or `control.txt` that somebody changed into what is
no number or no time is now named. The third is the one of the small changes:
DHSVM left a flow, but not that of the outlet, and EF5 stood beside it. All
three have tests.

wader was asked with two versions about all eight inputs, `38c2e60` with 37
rules and `94c5b3c` with 40. The three new rules find nothing in them, and
nothing else is different.

The pages were read on the screen and on paper, A4 and Letter.

## The last run

The tables here, the mistakes, the short runs and the two pages in
`docs/reports/` come from one run of `t19_report.py` with the last code of the
pull request, on 2026-12-29 from 09:42 to 10:00 UTC. It made every build again
and every run of both models, those of PNNL's case and of the present cases
too. The run before it had the same flows, mass errors and checks.

The two pages differ from those of the run before in three things only: the
times of the build and of the output; the sentence of part 6 on the two sums of
the precipitation, which is new; and, for B, the checksum of the outline of the
basin. That outline is a GeoPackage, which keeps the time at which it was
written, so nobody could have made the same checksum again. The script gives it
a fixed time now, and all twelve that it writes for Chiwawa in one run are the
same file.

B was also run alone (`t19_report.py EF5 WORK chiwawa`), with nothing but
public files and without EF5. That takes 10 minutes. All criteria are met, and
the flows, the mass errors and the checks are the same.

## The questions for the reader

Of B, `docs/reports/chiwawa.html`. The answers are those that the file gives;
whoever wants to be the reader should go to the file first.

<details>
<summary>The eighteen questions and where the answers stand</summary>

| | question | answer | part |
|---|---|---|---|
| 1 | Where is the basin, how large is it, and how large is a cell? | 47.999° N, 120.789° W; 445.95 km2; 90 m | 1 |
| 2 | Where does the water leave it, and is there another outlet? | At reach 506, row 418, column 262, 643.28 m. There is no other | 2 |
| 3 | Does all of the basin drain to a channel? If not, how much does not, and why was that accepted? | No: 234 of 55,056 cells, 0.43%, in 8 places. They are flats in PNNL's DEM, which is not changed; 2% is allowed | 2 |
| 4 | How many reaches are there, and how deep are the channels cut? Where does that depth come from? | 506; 0.92 to 1.44 m; 0.95 of the depth of the soil, a rule and no measurement | 3 |
| 5 | Which DEM is it, and may it be used and passed on? | `dem.bin` of PNNL's Chiwawa example at `e6f333d`, written as a GeoTIFF; yes, BSD 2-clause | 8 |
| 6 | Where do the soil classes and their numbers come from? | One class for the whole basin, given by the user, with the numbers of PNNL's INPUT file | 4, 9 |
| 7 | Where does the vegetation come from, and for which year does it hold? | One class, likewise. It stands for 1970-10-01 and stays the same | 4, 9 |
| 8 | Where does the weather come from, and how much precipitation falls in the time? | 13 places of `LivnehForcing` in PNNL's example; 1,576 mm | 1, 4, 8 |
| 9 | Which clock do the times have? | UTC-8, and a step has the time at which it begins | 1 |
| 10 | Which period was run, with which step, and from which state? | 1970-10-01 to 1971-10-01, 3 h, from the state at the end of another run, of 1971-10-01 | 6 |
| 11 | Did the model come to its end? How large is its mass error, and is that much? | Yes, 2,920 of 2,920 steps; 0.004 mm, 0.0003% of the precipitation, where 0.1% or 0.5 mm is allowed, whichever is more | 1, 6 |
| 12 | What did wader find? Which of it was expected, and why? | The clock, 1 error, because PNNL's case reads its weather three hours late and the comparison keeps that; the 8 places of question 3. Both are listed in the configuration | 5 |
| 13 | With what is the flow compared? Was that measured? | With DHSVM's flow from PNNL's own input, without the snow of its first state and with it; no | 7 |
| 14 | How large is the difference over the year and from November to March, at the outlet and where it is largest? | At the outlet +0.05 and -0.04%. The largest are +0.15% at 113 km2 and -0.25% at 30 km2; with the snow of the first state -3.78 and -4.45% at 113 km2 | 7 |
| 15 | Which numbers are calibrated for this basin, and which are not? | casewright calibrated none; of those that the user gave only the user knows | 9, 11 |
| 16 | Which constants of DHSVM are taken from another basin? | 14 of the 16 are those of PNNL's Chiwawa example, which is this basin | 9 |
| 17 | What may one not conclude from this case? | Whether the flow is right, for it was compared with no measured flow; and six more | 11 |
| 18 | How would you make it again? | With the configuration, the versions, the checksums and the commands of the file | 8, 10 |

</details>

## What this does not show

- That somebody understands the page who has seen neither the work nor the
  answers. That is what is left of criterion 8.
- That a case is right. The page repeats the checks of the build and of wader,
  and a mistake that none of them knows is not on it.
- Anything about snow in EF5: that comes with the second pull request of #74,
  and no case here has it.
- A comparison with a gauge. The report takes one, and tests have one; the
  first real one is T23.
- Other browsers than Chromium, and paper that was in a printer.
