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
| B | Chiwawa, 446 km2, October 1970 to September 1971 with PNNL's weather and values | DHSVM | PNNL's case without its old snow, and that with it |
| C | Camp Branch with the file of a station, as in T18 | DHSVM | the present case |
| D | Arrowwood, likewise | DHSVM | the present case |

The reports of A and B are in `docs/reports/`. The files of C and D are not
public. Their reports went to the owner of the files, and so did what their
first pages say. The tables here have no rain and no flow of them, only by how
many percent the flow differs, as in T18.

## The criteria: eight of nine are met, and the ninth is the reader

(`reports.csv`; pyflwdir / GRASS)

| | limit | A | B | C | D |
|---|---|---|---|---|---|
| 1. size of the file, kB | 2,000 | 118 / 117 | 303 / 288 | 129 / 127 | 122 / 123 |
| 1. scripts, and files that it loads | 0 | 0 | 0 | 0 | 0 |
| 1. bytes that differ in a second call | 0 | 0 | 0 | 0 | 0 |
| 3. cells of the tables that were made again, of them numbers | all | 1,232; 1,156 / 1,152 | 1,229 / 1,252; 1,409 / 1,443 | 1,169; 998 | 1,169; 998 |
| 3. of these another one | 0 | 0 | 0 | 0 | 0 |
| 4. rows of flow, and numbers in each, as in T18 | all | none | 16 of 16; 5 of 5 | 8 of 8; 8 of 8 | 8 of 8; 8 of 8 |
| 6. constants of DHSVM that the build says are PNNL's, and that are | the same | 13, the same | 14, the same | 12, the same | 12, the same |
| 7. lines that the build printed, and that `build.txt` has | the same | 52, the same | 39 / 42, the same | 29, the same | 29, the same |
| 9. sheets of A4, of Letter |  | 19; 19 / 20 | 20; 21 | 17; 19 | 17; 19 |
| 9. what is wider or higher than a page, or cut | none | none | none | none | none |

2\. Each of the eight has the eleven parts. What is not there is named as not
done: for A a flow to compare with, for the others EF5.

4\. All 32 rows of flow are those of T18's record, `flow_change.csv`, number by
number as printed there, 208 in all (`flows.csv`).

5\. Fourteen mistakes were made on purpose, and the first page tells each of
them (below).

8\. **Open.** The reader is the reviewer of the pull request, who gets
`docs/reports/chiwawa.html` before the code, and nothing else. The questions
were set in issue #76, before the report was written, and are repeated below.

## What was changed in the specification: the mass error

Issue #76 allows DHSVM's mass error 0.1% of the precipitation. The code allows
0.1% **or 1 mm**. The first case of ten days that was made for the mistakes
showed why: the error is DHSVM's rounding (`end_to_end_2026_12_28.md`), it is
there without rain too, and then a share says nothing. So eight short runs were
made on each of two basins, over the days with the least and with the most
precipitation (`short_runs.csv`):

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
called not passed, and nothing is wrong with them. A run in which water is lost
by a mistake is far beyond both: a tenth of the rain of ten wet days is 4.7 mm.
The 43 runs of T18 have at most 0.44 mm in one to three years.

## Fourteen mistakes

Each is made in a copy of the same case: Camp Branch, ten wet days from
2017-04-01 05:00 UTC on, for DHSVM and EF5, in which everything is in order
before. The page then says (`mistakes.csv`):

| mistake | what the first page says |
|---|---|
| EF5 was not started. | EF5 came to its end: **not done**, EF5 has not run |
| DHSVM is killed on its way. | DHSVM came to its end: **not passed**, 15 of 240 steps |
| A constant is changed by hand after the run. | DHSVM has read the input that is there now: **not passed**, 1 file newer, such as INPUT |
| A tenth of the precipitation is missing. DHSVM made no such error here; the number is changed in its file. | The mass error of DHSVM: **not passed**, 10.000%, 4.67 mm of 47 mm |
| Nobody asked wader. | Errors in the input of DHSVM that nobody expected: **not done**, there is no file wader.json |
| wader was asked about the same input in another folder. | Errors in the input of DHSVM that nobody expected: **not done**, wader was asked about another folder |
| The meridian of DHSVM's clock is that of Greenwich, and wader is asked about it before the run. | Errors in the input of DHSVM that nobody expected: **not passed**, 1 error of DHSVM-CFG-001; 1 warning that nobody expected |
| The configuration lists what wader does not find here. | Findings of wader that were expected: **not passed**, fewer than expected: DHSVM-NET-014 |
| A file of the folder precip is gone, and EF5 runs. | EF5 found the precipitation of every step: **not passed**, it took 1 step for dry |
| A file of the folder pet is gone, and EF5 runs. | The log of EF5: **not passed**, 1 step without a PET file, read as zeros |
| Nobody kept the log of EF5. | The log of EF5: **not done**, nobody kept it as ef5.log. Files other than those of the precipitation that EF5 did not find are named there alone |
| The flow to compare with ends on the eighth day. | The flow of DHSVM beside the run before, the outlet: **not done**, at most 0.00%, in 49 of 120 steps |
| There is no flow to compare with. | The flow beside another run or a gauge: **not done**, the configuration names none to compare with, report.flows |
| The configuration was changed after the build. | The configuration is the one of the build: **not passed**, 1 key changed: channels.manning_n |

## The second program

`report_again.py` reads the page as a browser would and the files of the models
with readers of its own. It imports nothing of the package. It computes each
number of each table again and compares what is printed: the areas and the
reaches, the classes, the months of the weather, the sunlight, the water
balance, the flows, the constants, the parameters and the options. A cell of
text, such as a source or a unit, has to be the same too.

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

1,814 tests pass with Python 3.12 and with 3.11, and none is skipped. 361 of
them came with this task.

To see whether the tests would notice a fault, 385 small changes were made in
the new code, one at a time: a limit moved, a sign turned, a line left out, a
word swapped. The first tests did not notice 87 of them. One of these makes no
difference to the command, two were in lines that are gone, and each of the
others has a test now.

The last reading of the code found two cases in which the command stopped with
an error of Python and wrote no page. A model that has just begun has files
that are there and still empty, because both models write in blocks; the page
now says "0 of 8,760 steps". And a line of `INPUT` or `control.txt` that
somebody changed into what is no number or no time is now named. Both have
tests.

wader was asked with two versions about all eight inputs, `38c2e60` with 37
rules and `94c5b3c` with 40. The three new rules find nothing in them, and
nothing else is different.

The pages were read on the screen and on paper, A4 and Letter.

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
| 5 | Which DEM is it, and may it be used and passed on? | `dem.bin` of PNNL's Chiwawa example at `e6f333d`; yes, BSD 2-clause | 8 |
| 6 | Where do the soil classes and their numbers come from? | One class for the whole basin, given by the user, with the numbers of PNNL's INPUT file | 4, 9 |
| 7 | Where does the vegetation come from, and for which year does it hold? | One class, likewise. It stands for 1970-10-01 and stays the same | 4, 9 |
| 8 | Where does the weather come from, and how much precipitation falls in the time? | 13 places of `LivnehForcing` in PNNL's example; 1,576 mm | 1, 4, 8 |
| 9 | Which clock do the times have? | UTC-8, and a step has the time at which it begins | 1 |
| 10 | Which period was run, with which step, and from which state? | 1970-10-01 to 1971-10-01, 3 h, from the state at the end of another run, of 1971-10-01 | 6 |
| 11 | Did the model come to its end? How large is its mass error, and is that much? | Yes, 2,920 of 2,920 steps; 0.004 mm, 0.0003% of the precipitation, where 0.1% or 1 mm is allowed | 1, 6 |
| 12 | What did wader find? Which of it was expected, and why? | The clock, 1 error, because PNNL's case reads its weather three hours late and the comparison keeps that; the 8 places of question 3. Both were expected | 5 |
| 13 | With what is the flow compared? Was that measured? | With DHSVM's flow from PNNL's own input, without the snow of its first state and with it; no | 7 |
| 14 | How large is the difference over the year and from November to March, at the outlet and where it is largest? | At the outlet +0.05 and -0.04%. The largest are +0.15% at 113 km2 and -0.25% at 30 km2; with the old snow -3.78 and -4.45% at 113 km2 | 7 |
| 15 | Which numbers are calibrated for this basin, and which are not? | casewright calibrated none; of those that the user gave only the user knows | 9, 11 |
| 16 | Which constants of DHSVM are taken from another basin? | 14 of the 16 are those of PNNL's Chiwawa example, which is this basin | 9 |
| 17 | What may one not conclude from this case? | Whether the flow is right, for it was compared with no measured flow; and six more | 11 |
| 18 | How would you make it again? | With the configuration, the versions, the checksums and the commands of the file | 8, 10 |

</details>

## What this does not show

- That a stranger understands the page. That is criterion 8.
- That a case is right. The page repeats the checks of the build and of wader,
  and a mistake that none of them knows is not on it.
- Anything about snow in EF5: that comes with the second pull request of #74,
  and no case here has it.
- A comparison with a gauge. The report takes one, and tests have one; the
  first real one is T23.
- Other browsers than Chromium, and paper that was in a printer.
