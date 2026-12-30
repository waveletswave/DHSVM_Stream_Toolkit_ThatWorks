# The check report (T19), 2026-12-29

DHSVM-PNNL `e6f333d`, EF5 `chrimerss/EF5@ac5b513`, wader `ca3fdf2` with 40
rules for DHSVM, pyflwdir 0.6.0, GRASS 8.3.2, Chromium 159. Scripts in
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

The report is as it is after three reviews of its pull request and two tests
with readers who had seen nothing of the work. What these found stands where it
belongs.

The reports of A and B are in `docs/reports/`. The files of C and D are not
public. Their reports went to the owner of the files, and so did what their
first pages say. The tables here have no rain and no flow of them, only by how
many percent the flow differs, as in T18.

## The criteria: all nine are met, and one question is asked once more

(`reports.csv`; pyflwdir / GRASS)

| | limit | A | B | C | D |
|---|---|---|---|---|---|
| 1. size of the file, kB | 2,000 | 130 / 129 | 320 / 306 | 140 / 139 | 133 / 134 |
| 1. scripts, and files that it loads | 0 | 0 | 0 | 0 | 0 |
| 1. bytes that differ in a second call | 0 | 0 | 0 | 0 | 0 |
| 3. cells of the tables that were made again; numbers in them | all | 1,335; 1,258 / 1,254 | 1,329 / 1,352; 1,725 / 1,755 | 1,257; 1,115 | 1,257; 1,114 |
| 3. of these another one | 0 | 0 | 0 | 0 | 0 |
| 4. rows of flow, and numbers in each, as in T18 | all | none | 16 of 16; 5 of 5 | 8 of 8; 8 of 8 | 8 of 8; 8 of 8 |
| 6. constants of DHSVM that the build says are PNNL's, and that are | the same | 13, the same | 14, the same | 12, the same | 12, the same |
| 7. lines that the build printed, and that `build.txt` has | the same | 53, the same | 39 / 42, the same | 29, the same | 29, the same |
| 9. sheets of A4, of Letter | | 22; 22 | 23 / 24; 25 | 19; 20 | 19; 20 |
| 9. what is wider or higher than a page, or cut | none | none | none | none | none |

2\. Each of the eight has the eleven parts. What is not there is named. For A
that is a flow to compare with, not done; for the others it is EF5, which does
not apply, because these cases are not made for it.

4\. All 32 rows of flow are those of T18's record, `flow_change.csv`, number by
number as printed there, 208 in all (`flows.csv`).

5\. Thirty-two mistakes were made on purpose, the ten kinds of the issue among
them. The first page tells 31 of them by the word of a check. One check stays
passed, and the number beside it tells the mistake (below).

8\. A reader who had seen neither the work nor the answers could answer 14 of
the 18 questions in full, and 4 in part. What those lacked was put into the
report, and another such reader was asked the four. All four answers are right,
and by the third review that is enough. For the last one, how to make the case
again, they looked for some things that were not there. These are in the report
now, so **that one question is asked once more**. The next section has more.

## The readers

The questions were set in issue #76, before the report was written. The first
reader was the reviewer of the pull request. They found all 18 answers, but had
read them in this record before, so that was no test. The second had seen
neither the work nor the answers: a new conversation with Claude that got the
file `chiwawa.html`, as it was at `9248150`, and the questions, and nothing
else. It answered 14 questions in full and wrote down 25 places that are hard
to understand, easy to misread, or do not agree.

| what could be answered in part | what was missing | what the page said then |
|---|---|---|
| 5. Which DEM is it, and may it be used and passed on? | which elevation product it is; what the name of the licence allows | part 8: PNNL does not say which product. The licence lets the file be used and passed on, also changed, as long as its notice goes with it |
| 7. For which year does the vegetation hold? | the year; "it stands for 1970-10-01" sounded like one | part 4: nobody said for which year the class holds, so the case takes it for that of 1970-10-01, where the period starts |
| 16. Which constants of DHSVM are taken from another basin? | where the two come from that PNNL's example does not have | part 9: the basin lies on the map of that example, so none is from another basin. For those two DHSVM has a number of its own, and the table shows it |
| 18. How would you make it again? | the files, the way they were converted, the version of DHSVM | part 8 names the files with their place in PNNL's example, the scripts that converted them, and the checksums, those of the flows to compare with too. Part 10 has the programs with their addresses and versions |

Three places on the first page gave a wrong idea:

- *The largest difference is 0.25%.* That is between two runs of DHSVM with
  nearly the same input, and says nothing about the river. The page said that
  no flow was measured, but not that the other flow is DHSVM's too. Above the
  checks a table now has each comparison: beside what, whether that was
  measured, and the largest difference of a volume and of a month.
- *The other comparison was not there.* With the snow of PNNL's first state the
  flow of August is up to 37% away, at reach 458. That comparison has no limit,
  so it has no check. It is in the same table now.
- *wader found nothing.* It has 1 error and 8 warnings, all of them known, and
  the three rows of it were passed. They count the known ones now and name
  their rules.

Of the other 22 places 20 are changed. Two are not. The words "not done" stand
beside a basin that touches the edge of its elevation map, though somebody has
looked. Issue #76 has these words, and they are for what somebody still has to
judge; the row says now on which sides the map ends and that somebody has to.
And part 5 has 1,156 to 2,360 mm of precipitation in a year where part 4 has
1,155.0 to 2,358.1 mm. Part 5 has wader's own words, and a year of wader's has
365.25 days.

One of the 25 was a question about the numbers. The water in the basin at the
start is 332.2 mm in part 6 and 335.7 mm as the sum of what wader says in part
5. Both are right, and the page has the reason now (below).

**The third reader**, again a new conversation with Claude, got the page as it
was at `7b7555c` and these four questions. They answered 5, 7 and 16 in full.
What they could not find for 5 and 7, the elevation product and the year of the
vegetation, nobody has stated, and they found that the page says so. For 18
they had the right order: the run that starts cold, and then `build`, wader,
DHSVM and `report`. They had to look for it. That first run stood behind the
commands, so whoever types what the page says would have had no state to begin
with. And they did not find how the files in `given/` were made, the commits
of casewright and wader, and how the programs are installed. They also wrote
down eight places that are hard to understand. All of it is changed:

| what the third reader found | what the page says now |
|---|---|
| the run that comes first stands behind the commands | part 10 begins with it. It has commands of its own, and its configuration is told as the changes to the one that is printed |
| it is in `../first`, and nobody says from where | seen from the folder of `case.yaml` |
| no commit of casewright and of wader | the manifest of a case keeps the commit of the code that made it, and part 10 names it. wader's answer does not have wader's; the page says of which commit its 40 rules are |
| nothing on how the files were made that the configuration names | only the user knows. The configuration has a key for it now, `report.preparation`, and part 10 prints it, or says that it is not there |
| nothing on how the programs are installed, and which DHSVM ran | each of the repositories says the first in its README, and part 10 says so. The second it cannot say, for DHSVM writes its version into none of its files |
| the configuration is printed in two pieces, and the second is easy to miss | in one |
| the case takes the vegetation "for that of 1970-10-01", which reads like its year | the case has the first day of the period in the place of a date, and that says nothing of its age |
| `Dry1`, and "the user's, from PNNL's" | "overstory of 2.5 m over 15% of a cell, understory of 0.5 m"; "the user took them from" and the source |
| the build warns that 14 constants are those of PNNL's example, as if that were another basin | the build says whether the basin lies on the map of that example |
| part 2 does not say where the terms of the elevation map are, and part 4 not that part 8 knows more of the weather | both name part 8 |

What a reader is told to type was typed too, by the acceptance
(`by_its_report.csv`). For A it has the page and what the configuration on it
names, the files in `given/` and the downloads in the cache, and nothing else.
It writes the two configurations into empty folders and does what part 10 says,
for DHSVM, EF5 and wader. All 35,114 files that the models read in the two runs
come out as they were, byte for byte. So do the 38 that they wrote, but for the
seconds that EF5 took, and the 27 tables of the report, but for the time at
which the output was written.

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
| Camp Branch, the least | 1 | cold | 0.000 | -0.029 |  |
| Camp Branch, the least | 10 | cold | 0.000 | -0.025 |  |
| Camp Branch, the least | 10 | a state | 0.000 | +0.001 |  |
| Camp Branch, the least | 30 | cold | 0.167 | -0.026 | 15.569 |
| Camp Branch, the least | 30 | a state | 0.167 | +0.003 | 1.796 |
| Camp Branch, the most | 1 | cold | 3.705 | -0.019 | 0.513 |
| Camp Branch, the most | 10 | cold | 117.585 | -0.029 | 0.025 |
| Camp Branch, the most | 10 | a state | 117.585 | -0.001 | 0.001 |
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

**What the parts are of.** Issue #76 says that the report reads the files that
the models read. It does so for the constants, the options and the times.
Soil, vegetation, weather and channels are those of the standard case, from
which the build wrote the files, and the checksums say whether these are still
the same. Where DHSVM's own file has another number, part 3 says so. DHSVM has
the reaches in classes, with pyflwdir the 506 of Chiwawa in 85 and the 39 of
Camp Branch in 19. The bank height of a class is within 0.5 cm of that of its
reaches. Its width is the mean of theirs, which is up to 3.6 and 6.5% away from
that of one of them. DHSVM does not use it (`channel.c:304-319`): it has the
width of a channel in `stream.map.dat`, for each cell and as it is in the case.

**With what EF5 begins.** EF5 goes on without a grid of its first state that is
not there, and says so in its log alone. The second review ran it in another
folder, forgot the states, and put its output back, and the first page was in
order. Made again here, for the case of A: with its four grids the year has
653.4 mm of flow and October to December 66.8 mm, without them 595.1 and
20.6 mm. EF5 comes to its end with status 0, and its log has `not found!` four
times. So the report reads in the log which grids EF5 found and compares that
with the start in the configuration. A cold start that finds a state is told as
well.

**Of how much time a comparison is.** The review left 364 days out of a year,
and the page called the volume of the one day that was left passed. It says now
of how many days a comparison is, and one of less than half of the run is not
done.

**What wader is known to find** is listed with wader's own words (`says`). The
number of the rule and how many places it finds do not tell one mistake from
another.

## Thirty-two mistakes

Twenty-six are made in copies of the same case: Camp Branch, ten wet days from
2017-04-01 05:00 UTC on, for DHSVM and EF5, in which everything is in order
before. One is made on ten wet days of Chiwawa, where wader has findings that
are known, two on the year of Chiwawa, and three on that of Camp Branch. The
page then says (`mistakes.csv`, which has the other checks too that change with
a mistake):

| mistake | what the first page says |
|---|---|
| The files that DHSVM reads get twice the precipitation, before wader is asked and DHSVM runs. | DHSVM got the precipitation of the case: **not passed**, 93.46 mm, and the case has 46.73 mm |
| The soils get ten times the lateral conductivity in the input file of DHSVM, before wader is asked and DHSVM runs. | The input of DHSVM is the one that the build wrote: **not passed**, 1 of its 23 files is changed: INPUT |
| The control file of EF5 gets twice the evapotranspiration, before EF5 runs. | The input of EF5 is the one that the build wrote: **not passed**, 1 of its 492 files is changed: control.txt |
| A constant is changed by hand after the run, and the file keeps its time, as it does with cp -p. | The input of DHSVM is the one that the build wrote: **not passed**, 1 of its 23 files is changed: INPUT |
| A file of the weather of DHSVM is removed after the run. | The input of DHSVM is the one that the build wrote: **not passed**, none of its 23 files is changed; 1 is missing: forcing/cell_0_1.txt |
| A constant is changed by hand after the run. | No input of DHSVM is newer than its output: **not passed**, 1 file newer, such as INPUT |
| EF5 was not started. | EF5 came to its end: **not done**, EF5 has not run |
| DHSVM is killed on its way. | DHSVM came to its end: **not passed**, 15 of 240 steps |
| The input file of DHSVM asks for three days less, before wader is asked and DHSVM runs. | DHSVM came to its end: **not passed**, 168 of 240 steps, for its input asks for 168 |
| A tenth of the precipitation is missing. DHSVM made no such error here; the number is changed in its file. | The mass error of DHSVM: **not passed**, 10.0002%, 4.673 mm of 47 mm; its lines do not add up: Mass Error (mm) is 4.673 mm, and its parts come to -0.029 mm |
| 999 mm flow into the channels by the balance of DHSVM, more than leaves by it. The number is changed in its file. | The mass error of DHSVM: **not passed**, 0.0621%, 0.029 mm of 47 mm; its lines do not add up: Total Outflow is 16.821 mm, and its parts come to 1,015.572 mm |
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
| Somebody puts the state of another time into the folder states of a case that begins cold, and EF5 runs. | EF5 began as the configuration says: **not passed**, it read 4 grids of a state, such as states/crest_SM_20170401_0500.tif |
| Nobody kept the log of EF5. | The log of EF5: **not done**, nobody kept it as ef5.log. Files other than those of the precipitation that EF5 did not find are named there alone |
| The flow to compare with ends on the eighth day. | The volume of the flow of DHSVM beside the run before, the outlet (3.39 km²): **not done**, largest difference 0.00% (all), in 2 of 10 days, less than half of the run, for the rest is not in both flows; daily NSE 1.0000 |
| There is no flow to compare with. | The flow beside another run or a gauge: **not done**, the configuration names none to compare with, report.flows |
| The configuration was changed after the build. | The configuration is the one of the build: **not passed**, 1 key changed: channels.manning_n |
| The files of the first state are elsewhere while EF5 runs, and are put back with their own time. (Camp Branch, the year) | EF5 began as the configuration says: **not passed**, it did not find 4 of the 4 grids of the state, such as states/crest_SM_20161001_0500.tif, and began without them |
| Half of the water leaves DHSVM in each step. The numbers are changed in its file. (Camp Branch, the year) | What runs into the channels of DHSVM leaves them at the outlet: **not passed**, 281.20 mm leave them, and by the balance it is 562.41 mm |
| A hundred times the water leaves DHSVM in each step. The numbers are changed in its file. (Camp Branch, the year) | What runs into the channels of DHSVM leaves them at the outlet: **not passed**, 56,240.78 mm leave them, and by the balance it is 562.41 mm |
| The meridian of DHSVM's clock is that of Greenwich, and wader is asked about it before the run. (Chiwawa, ten days) | The known findings of wader are unchanged: **not passed**, not as listed: DHSVM-CFG-001 |
| The flow to compare with is moved by 30 days from April to September, and as much water runs off as before. (Chiwawa, the year) | The volume of the flow of DHSVM beside PNNL's case without the snow of its first state, the outlet (445.95 km²): **passed**, largest difference +0.05% (all), in 360 of 365 days; daily NSE -0.3022 |
| The configuration leaves 364 of the 365 days of the run out of the comparison. (Chiwawa, the year) | The volume of the flow of DHSVM beside PNNL's case without the snow of its first state, the outlet (445.95 km²): **not done**, largest difference -0.52% (all), in 1 of 365 days, less than half of the run |

The flow that is moved by 30 days is passed, because the limit holds for
volumes, and the volume is right. The efficiency of the daily flow beside it is
what tells it: it was 0.9998 before.

Fourteen of them were there from the start. Twelve are mistakes that the first
review made and that the first page did not tell then: the precipitation, the
conductivity, the constant with the old time of its file, the file of the
weather, the three days less, the three numbers that cannot be, the two answers
of wader that lack rules, the clock of Chiwawa and the flow that is moved. One
was added beside them, the control file of EF5. Three came with the second
review: EF5 without its first state, EF5 with one that nobody asked for, and
the comparison of one day. Two came with the third: half of DHSVM's flow, and a
hundred times as much.

## The second program

`report_again.py` reads the page as a browser would and the files of the models
with readers of its own. It imports nothing of the package. It computes each
number of each table again and compares what is printed: the areas and the
reaches, the classes, the months of the weather, the sunlight, the water
balance, the flows, the constants, the parameters and the options. A cell of
text, such as a source or a unit, has to be the same too. So it makes the
checks of the first page again as well, with their words: the checksums of the
input, what DHSVM got as precipitation, the lines of its balance, the rules of
wader, the state that EF5 found. Of the running text it makes the sentences
with a result again, 23 to 26 on a page, such as those on the depths of the
channels or on the days on which two flows lie on each other. Not made again
are numbers in the text that only the build has, such as how many reaches do
not descend. It makes the commands and the configuration of part 10 as well,
and sees whether the changes that the page names turn that configuration into
the one of the run before. It does the same for the reports of the sixteen
short runs, which lack much of what a year has, such as a winter or any
precipitation: 987 to 1,402 numbers in each, and none is another
(`short_runs.csv`).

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

## Three numbers of the page that needed a reason

**The water in the basin at the start.** DHSVM prints it as `Initial Storage`.
wader adds up what stands in the files of the first state: the water in the
soil over its whole depth, on the ground, in the snow and in the canopy. The
two differ, and neither is wrong. A channel takes a part of the soil of its
cell away, and DHSVM leaves the water of that part out (`Aggregate.c:148-153`,
`CutBankGeometry.c:93-122` at `e6f333d`). What is left is rounding: DHSVM adds
up the cells one after the other in a number of 4 bytes. `report_again.py` does
the same from the maps, the root depths and `stream.map.dat`, mm over the
basin:

| case | begins | wader's sum | in the soil of the channels | rounding of the sum | so DHSVM has to have | `Initial Storage` |
|---|---|---|---|---|---|---|
| Chiwawa, pyflwdir | from a state | 335.763 | -3.542 | -0.073 | 332.149 | 332.152 |
| Chiwawa, GRASS | from a state | 349.781 | -3.481 | -0.071 | 346.228 | 346.232 |
| Camp Branch, AORC, pyflwdir | from a state | 601.238 | -4.769 | -0.002 | 596.467 | 596.467 |
| Camp Branch, AORC, GRASS | from a state | 602.085 | -4.784 | -0.001 | 597.300 | 597.300 |
| Chiwawa, pyflwdir | cold | 220.716 | -1.408 | -0.192 | 219.116 | 219.116 |
| Camp Branch, AORC, pyflwdir | cold | 526.256 | -3.273 | +0.025 | 523.008 | 523.008 |

In the eight cases and the sixteen short runs what it gets is within 0.004 mm
of what DHSVM printed. It had only the channels at first, and allowed 0.1 mm.
The short runs of Chiwawa that begin cold had 0.19 mm left then, and the
acceptance did not pass before that had its reason.

**What runs into the channels, and what leaves the basin.** `ChannelInt` of
DHSVM's balance is the first, the outlet in `Streamflow.Only` the second.
Between the two lie the flow of the first step, which DHSVM writes only as a
sum of all outlets (the first line of `Stream.Flow`), and the change of the
water in the channels (`Channel.State` at the start and at the end), mm over
the basin:

| case | `ChannelInt` | the outlet | first step | change of the water in the channels | left |
|---|---|---|---|---|---|
| Chiwawa, pyflwdir | 1357.905 | 1357.789 | +0.1132 | +0.0012 | +0.0016 |
| Chiwawa, GRASS | 1341.121 | 1341.007 | +0.1138 | +0.0011 | -0.0005 |
| Camp Branch, AORC, pyflwdir | 562.449 | 562.408 | +0.0425 | +0.0000 | -0.0013 |
| Camp Branch, AORC, GRASS | 562.095 | 562.052 | +0.0416 | +0.0000 | +0.0012 |

In 35 runs of 1 day to 3 years, which these scripts and those of T18 leave,
0.0117 mm are left at most. That is in three years, and 0.0004% of what ran
into the channels; in the runs of 1 to 30 days it is 0.0005 mm at most (by
hand).

After the second review the page gave the first step and the change as the
reason for the difference, however large it was. The third review halved every
number of the flow of A in DHSVM's file, and then took a hundred times as much.
Both times the first page stayed in order, and that reason stood in part 6. The
page now has the two numbers as well. Only where nothing is left does it call
them the reason; else it says that the two do not go together. The first page
has a check of it, within 0.01% or 0.05 mm, whichever is more, and both
mistakes are among those above. Where one of the files is not there nobody can
say it, and that is not done.

**What the shadows of the mountains are worth.** The page, the README and the
plan said that a year on Chiwawa has 7% more flow without them. The second
review found that this is so in the first year from PNNL's state alone. The
runs were made again here: PNNL's case, with nothing changed but `Shading`, for
the year twice, without the first five days, at the outlet:

| both runs begin with | year | November to March | highest 1% of the steps | daily NSE |
|---|---|---|---|---|
| PNNL's first state | +6.94% | -5.35% | +26.26% | 0.813 |
| the state at the end of their own first year | +3.78% | -12.86% | +28.66% | 0.784 |

The cases of this package begin with a state at their own end. So the page
gives both numbers now.

## The tests

2,292 tests pass with Python 3.12 and with 3.11, and none is skipped. 664 of
them came with this task, 44 of these after the test with the third reader and
46 after the third review; 98 are those of the second part of T20.

To see whether the tests would notice a fault, 385 small changes were made in
the new code, one at a time: a limit moved, a sign turned, a line left out, a
word swapped. The first tests did not notice 87 of them. One of these makes no
difference to the command, two were in lines that are gone, and each of the
others has a test now. Another 200 were made in what changed after the first
review. The tests did not notice 19 of these at first. Two were in lines that
are gone, one showed a fault of the command, and all others have a test now.
Another 200 were made in what changed after the second review. The tests did
not notice 24 of these at first. Five were in code that made no difference and
is gone, one makes no difference and stays, and the other 18 have a test now.
Another 141 were made in what changed after the third reader's test. The tests
did not notice 24 of these at first. Five were in a first form of `commit.py`,
which is written in a simpler way now, and the other 19 have a test. Another 72
were made in what changed after the third review. The tests did not notice 8 of
these at first. One was in code that made no difference and is gone, and the
other 7 have a test now.

Three cases were found in which the command stopped with an error of Python and
wrote no page. A model that has just begun has files that are there and still
empty, because both models write in blocks; the page now says "0 of 8,760
steps". A line of `INPUT` or `control.txt` that somebody changed into what is
no number or no time is now named. The third is the one of the small changes:
DHSVM left a flow, but not that of the outlet, and EF5 stood beside it. All
three have tests.

wader was asked with two versions about all eight inputs, `38c2e60` with 37
rules and `94c5b3c` with 40. The three new rules find nothing in them, and
nothing else is different. A third one, `ca3fdf2`, has the same 40 rules for
DHSVM, and the answers of the last two about 19 inputs of DHSVM are the same,
byte for byte (by hand). It has three rules for EF5 too. The seven inputs of
EF5 that belong to these cases pass them (by hand). The report does not take
that answer yet (PLAN.md, section 7).

The pages were read on the screen and on paper, A4 and Letter.

## The last run

The tables here, the mistakes, the short runs and the two pages in
`docs/reports/` come from one run of `t19_report.py` at `d20b187`, on
2026-12-30 from 03:33 to 03:52 UTC, and the pages name that commit. It has the
second part of T20, what was changed after the third reader's test (`a7047e7`)
and what was changed after the third review. The run made every build again and
every run of both models, those of PNNL's case and of the present cases too.
All criteria are met.

No model sees these changes. The script keeps 33 folders that a build wrote.
The 71,351 files in them that a model reads have the checksums that they had
before `a7047e7`, and so every number of `flows.csv` is the same, every mass
error, and the word of every check that was there before.

With the second part of T20 the build says one thing more for A, that EF5's
store of the interflow has no upper limit, so the page has 53 lines of the
build and not 52. With the network of GRASS EF5's flow is 651.3 mm in the year
and not 653.2, because 49 cells of the hillsides have another slope now
(`ef5_input_set_2026_12_28.md`). No other flow, no check, no mistake and no
short run became another one by it.

One run was not in order, that of 2026-12-29 from 22:15 to 22:36 UTC. In the
five short runs of Chiwawa that begin cold, 0.19 mm of `Initial Storage` had no
reason. They have one now (above). The page says it, and the second program
calculates it. The flows, the mass errors and the checks were the same.

The flows of Chiwawa, and those of Camp Branch and Arrowwood with the files of
their stations, are those of `9248150`, the state after the first review, in
every number of `flows.csv`. Camp Branch with AORC has another flow of DHSVM,
562 mm at the outlet and 593 mm before, because `main` has the leaf areas of
three forests measured now (`leaf_area_2026_12_29.md`). EF5 reads no leaf area,
and its 653 mm are the same.

The outline of the basin is a GeoPackage, which keeps the time at which it was
written. The script gives it a fixed one. So all twelve that it writes for
Chiwawa in one run are the same file, and somebody else can make the checksum
in the report of B again.

B was also run alone (`t19_report.py EF5 WORK chiwawa`), at `a7047e7`: in new
folders, from a new clone of the repository, with nothing but public files and
without EF5. That took 11 minutes. All criteria were met, and its page was the
one of the run of all four cases but for two times.

## The end of M3

AGENTS.md asks for two reruns at the end of a milestone. The Camp Branch
regression is part of `python -m pytest` (2,104 tests pass, with GRASS). The
one-year benchmark of Chiwawa is the script of T11: its ten runs were made from
the start with the code of this pull request, and its nine tables came out as
they are in `chiwawa_flows_2026_12_26/`. The five tables of T09, for Camp
Branch and for the short reaches, are those of `channels_2026_12_26/`. All 14
are byte for byte the same. So nothing in M3 has changed a network, a cut depth
or a flow of M1.

## The questions for the reader

Of B, `docs/reports/chiwawa.html`. The answers are those that the file gives;
whoever wants to be the reader should go to the file first.

<details>
<summary>The eighteen questions and where the answers stand</summary>

| | question | answer | part |
|---|---|---|---|
| 1 | Where is the basin, how large is it, and how large is a cell? | 47.999° N, 120.789° W; 445.95 km2; 90 m | 1 |
| 2 | Where does the water leave it, and is there another outlet? | At reach 506, row 418, column 262, 643.28 m. There is no other | 2 |
| 3 | Does all of the basin drain to a channel? If not, how much does not, and why was that accepted? | No: 234 of 55,056 cells, 0.43%, in 8 places. They are flats in PNNL's DEM, which is not changed; 2% is allowed, because it is 1.81% with the network of GRASS | 2 |
| 4 | How many reaches are there, and how deep are the channels cut? Where does that depth come from? | 506; 0.92 to 1.44 m; 0.95 of the depth of the soil, a rule and no measurement | 3 |
| 5 | Which DEM is it, and may it be used and passed on? | `dem.bin` of PNNL's Chiwawa example at `e6f333d`, written as a GeoTIFF; PNNL does not say which elevation product it is from. Yes, both: BSD 2-clause, with its notice. The file with these terms is in PNNL's repository since `d9a7d10`, 2026-12-19 | 8 |
| 6 | Where do the soil classes and their numbers come from? | One class for the whole basin, given by the user, with the numbers of PNNL's INPUT file | 4, 9 |
| 7 | Where does the vegetation come from, and for which year does it hold? | One class, likewise: trees of 2.5 m over 15% of a cell, and plants of 0.5 m below. For which year it holds nobody said, and it stays the same in the whole run | 4, 9 |
| 8 | Where does the weather come from, and how much precipitation falls in the time? | 13 places of `LivnehForcing` in PNNL's example, by its name the data of Livneh and others; 1,576 mm | 1, 4, 8 |
| 9 | Which clock do the times have? | UTC-8, and a step has the time at which it begins | 1 |
| 10 | Which period was run, with which step, and from which state? | 1970-10-01 to 1971-10-01, 3 h, from the state at the end of another run, of 1971-10-01 | 1, 6 |
| 11 | Did the model come to its end? How large is its mass error, and is that much? | Yes, 2,920 of 2,920 steps; 0.004 mm, 0.0003% of the precipitation, where 0.1% or 0.5 mm is allowed, whichever is more | 1, 6 |
| 12 | What did wader find? Which of it was expected, and why? | The clock, 1 error, because PNNL's case gets its weather three hours late and the comparison keeps that; 8 warnings for the 8 places of question 3. Both are listed in the configuration, so all of it was expected | 1, 5 |
| 13 | With what is the flow compared? Was that measured? | With DHSVM's flow from PNNL's own input, without the snow of its first state and with it; no | 1, 7 |
| 14 | How large is the difference over the year and from November to March, at the outlet and where it is largest? | At the outlet +0.05 and -0.04%. The largest are +0.15% at 113 km2 and -0.25% at 30 km2; with the snow of the first state -3.78 and -4.45% at 113 km2 | 7 |
| 15 | Which numbers are calibrated for this basin, and which are not? | casewright calibrated none; of those that the user gave only the user knows | 9, 11 |
| 16 | Which constants of DHSVM are taken from another basin? | None. 14 of the 16 are those of PNNL's Chiwawa example, which is this basin. The other two are not in the example, and the page has the number that DHSVM takes for them by itself | 9 |
| 17 | What may one not conclude from this case? | Whether the flow is right, for it was compared with no measured flow; and seven more | 11 |
| 18 | How would you make it again? | First the run that starts cold, in `../first` seen from the folder of `case.yaml`: `build`, DHSVM. Then this case from the state at its end: `build`, wader, DHSVM, `report`. The page has the commands, both configurations and the programs with their addresses and commits. One script of casewright makes all of it from PNNL's example, the files in `given/` too. The checksums tell whether the files are the same | 8, 10 |

</details>

## What this does not show

- That a reader finds the whole answer to question 18. It is asked once more.
- That a person understands the page. All readers were conversations with
  Claude.
- Which files a model read. None of the two writes that. An input that was
  another one while the model ran, and was put back with its old time, looks
  untouched, and part 11 says so.
- That a case is right. The page repeats the checks of the build and of wader,
  and a mistake that none of them knows is not on it.
- A year with snow in EF5: none of the four cases has it. Ten days of Chiwawa
  with EF5's Snow-17 and DHSVM were made by hand when this came together with
  the second pull request of #74. The second program computes every number of
  that report again. With one of the four grids of the snow's first state away
  while EF5 runs, the first page says that EF5 did not find 1 of the 8 grids of
  its state.
- A comparison with a gauge. The report takes one, and tests have one. The
  first real one came with T23: `docs/reports/chiwawa_gauge.html`, described in
  `chiwawa_gauge_2026_12_30.md`.
- Other browsers than Chromium, and paper that was in a printer.
