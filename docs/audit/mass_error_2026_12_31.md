# DHSVM's mass error without its rounding, 2026-12-31

The check report (T19) holds the mass error of DHSVM against a limit, 0.1% of
the precipitation or 0.5 mm, whichever is more. It now takes the rounding of
DHSVM's own sums away before it does so. The limit is as it was. Decided by the
maintainer on 2026-12-31. DHSVM is `e6f333d`. Scripts:
`scripts/acceptance/t19_mass_error.py`, `t19_report.py` and `report_again.py`;
tables in `mass_error_2026_12_31/`. Public data only.

`casewright` is the name that Forktail had until January 1, 2027.

## What was wrong

The user guide has a case of one month on Cane Creek, 21,675 cells of 30 m.
DHSVM says of it that 0.985 mm do not add up, 0.9% of the rain. The report did
not pass that: "Rounding does not explain it: this run loses water or makes
some". But it is rounding, and no water is lost (`quick_start_2026_12_30.md`).

It was wrong the other way as well. A copy of DHSVM that loses 1 mm of water in
the same month says -0.018 mm, and the report passed it.

A wider limit is no way out. On cells of 5 m the error reaches 44 mm on the way
through a year. A limit that allows so much hides 44 mm of lost water.

## What DHSVM rounds

DHSVM keeps its numbers in 4 bytes, which are seven digits, and adds up all
cells of the basin in such a number, one after the other. Two of these sums
matter.

**The water in the basin** (`Aggregate.c:58-167`). The balance takes the sum
after the last step less the one at the start. On Cane Creek 21,675 cells with
1.40 m of water make 30,400 m. The next number that DHSVM knows there is 2 mm
further, and each layer of each cell that is added is rounded to that. Many
cells are alike, above all at a cold start, and are rounded to the same side.
So the sum is 0.910 mm too small at the start and 0.073 mm too large at the
end, as a mean over the basin, and 0.984 of the 0.985 mm are nothing else.

**What falls** (`Aggregate.c:83`, `MassBalance.c:81-89`). The precipitation of
all cells is added up in the same way in each step, and the balance takes that
sum for what came in. In the month above this makes less than 0.001 mm. But
rain that is the same everywhere is rounded to the same side in each cell. So a
storm was put on the 781,043 cells of 5 m, 10 mm in each of ten hours. The case
has 100.005 mm then, with the change by the elevation, and DHSVM has
98.932 mm. As much is missing in its balance. If the first sum alone is put
right, 1.072 mm are left, and the report would say that this run makes water.
Its check of the precipitation was not passed either, because it allows 0.1%.

## What the report does now

- It adds up the water in the states at the start and at the end once more, in
  the order of DHSVM: in numbers of 4 bytes as DHSVM does it, and in numbers of
  8 bytes. The first of these has to be the sum that DHSVM printed, within
  0.01 mm. Then the difference of the two is its rounding
  (`src/casewright/report/storage.py`, which says what DHSVM takes for the
  water in a cell).
- What fell it knows from the case, spread over the cells as DHSVM does it
  (`rain.py`). What the sum of DHSVM has more or less than that is its
  rounding, if a rounding can make as much. For n like numbers that is n x
  2^-25 of their sum: 0.07% with 21,675 cells, 2.3% with 781,043. Where much
  more falls in the north than in the south it can be more, in an hour of rain
  above all (review of #102, section 7 of PLAN.md).
- What is left without the two is held against the limit. The page says how far
  each sum is off. Above the limit it says "Rounding does not explain it", and
  whether the run loses water or makes some.
- Without the state at the end (`output.state_at_end: false`), or if it is not
  the one of the balance, nobody can say how much is rounding. The page says
  why and how much it can be at most, and the check is not done, unless that
  much changes nothing.
- If something else came in than the case has, nobody can say how far the sum
  of that is off. The page says how much it can be at most, and the check is
  not done, unless that much changes nothing ("Another storm than that of the
  case").
- The check whether DHSVM got the precipitation of the case still allows 0.1%
  or 0.05 mm. Where the sum of DHSVM is further off, and rounding can make as
  much, the balance tells. If it adds up with what the case has, within that
  limit, the check is passed, and the page says why. If it adds up with the sum
  of DHSVM and not with the case, something else came in or water is lost, and
  it is not passed. Else it is not done.

DHSVM itself is not changed. One word would do for the first sum, `double` for
`float` in `data.h:629`. The report knows a DHSVM in which somebody changed
that word, or gave all these sums 8 bytes. What it prints is one of the sums
with more digits then, and the page says so. At first the check was not done
for any run of such a DHSVM (review of #100).

## Another storm than that of the case

Somebody can change a file of the weather after the build, to try a larger
storm for instance. The first page tells it, because the report compares the
input with that of the build, and the precipitation with that of the case. But
DHSVM rounds the sum of the other storm too, and nobody can say by how much.
The review of #100 took 5 mm out of the storm on 5 m. 0.902 mm were left, the
rounding of that sum, and the page said that rounding does not explain it and
that the run makes water.

So each hour of that storm was multiplied by one number, and DHSVM ran as it is
and as a copy that loses water in the last step (by hand, in mm):

| comes in | is lost | DHSVM has | it says | the report leaves | the sum can be off by | the check of the mass error was | and is |
|---|---|---|---|---|---|---|---|
| 95.005 | none | 94.102 | -9.898 | +0.902 | 2.19 | not passed | not done |
| 95.005 | 0.900 | 94.102 | -10.777 | +0.002 | 2.19 | passed | not done |
| 95.005 | 4.000 | 94.102 | -13.804 | -3.098 | 2.19 | not passed | not passed |
| 101.205 | none | 101.580 | -11.109 | -0.376 | 2.37 | passed | not done |
| 10.001 | 0.900 | 9.952 | -6.958 | -0.853 | 0.23 | not passed | not passed |

A rounding that nobody knows can be the whole of what is left, as in the first
row, and it can hide water that is lost, as in the second. The check whether
DHSVM got the precipitation of the case is not passed in any of them. Who wants
to try another storm gives it to the case and builds again. Then the report
knows what came in.

It is the same with the rain of the case where about as much water is lost as
the sum of that rain is off, for then the balance adds up with what DHSVM says
came in. With that storm as the build wrote it and 1.071 mm lost, the mass
error is not done, and the precipitation is not passed, "but then 1.072 mm of
water are lost" (by hand). So the page gives as the reason that the case may
have another precipitation. At first it said that the case has another one,
and that was not so there (review of #102). Another storm that differs from the
case by less than its rounding, 2.33 mm here, is not told from a rounding
(section 7 of PLAN.md).

## Whether that is right

`t19_mass_error.py` asks DHSVM itself. It builds four copies of it and runs
each case again with them. In the first copy the sum of the water in the soil
is in double precision, by one word of the source. In the second so are the
other sums of the water in the basin, and in the third those of what falls,
evaporates and runs off as well. The fourth adds up as ever, but in the last
step the soil of every cell loses 1 mm of water, and nothing in the balance
says so. All in mm over the basin (`evidence.csv`), first DHSVM as it is and
what the first three copies say:

| case | cells | precipitation | DHSVM says | off at the start | at the end | for the precipitation | the report leaves | exact sum of the soil | of all water | all sums exact |
|---|---|---|---|---|---|---|---|---|---|---|
| Cane Creek, 30 m, a month | 21,675 | 112.871 | +0.985 | -0.910 | +0.073 | 0.000 | +0.001 | +0.002 | +0.001 | +0.002 |
| Cane Creek, 10 m, a month | 195,224 | 112.878 | -1.368 | +0.781 | -0.580 | +0.011 | +0.004 | -0.008 | -0.008 | +0.002 |
| Cane Creek, 5 m, a week | 781,043 | 59.620 | +9.309 | +18.748 | +28.008 | -0.050 | -0.001 | +0.050 | +0.050 | 0.000 |
| Cane Creek, 5 m, an even storm of ten hours | 781,043 | 98.932 | -9.708 | +18.748 | +7.968 | -1.073 | -0.001 | +1.072 | +1.072 | 0.000 |
| Camp Branch, 28 m, a year | 4,276 | 1,187.585 | -0.046 | +0.025 | -0.002 | 0.000 | -0.020 | -0.019 | -0.019 | -0.019 |
| Chiwawa, 90 m, a year | 55,056 | 1,575.773 | +0.123 | -0.192 | -0.073 | -0.004 | 0.000 | +0.003 | +0.003 | 0.000 |

What the report leaves is what DHSVM gives with exact sums, within 0.002 mm.
The flow and the states at the end of the first three copies are those of DHSVM
as it is, byte for byte. So nothing but the balance had a wrong number. The
report passes these copies too. Of each it leaves what it leaves of DHSVM as it
is, within 0.003 mm, also of the 1.072 mm of the storm.

And the copy that loses 1 mm:

| case | DHSVM says | the report leaves | which check is not passed |
|---|---|---|---|
| Cane Creek, 30 m, a month | -0.018 | -0.999 | the mass error |
| Cane Creek, 10 m, a month | -2.360 | -0.997 | the mass error |
| Cane Creek, 5 m, a week | +8.318 | -1.000 | the mass error |
| Cane Creek, 5 m, an even storm of ten hours | -10.674 | -1.001 | the precipitation |
| Camp Branch, 28 m, a year | -1.046 | -1.019 | none, 0.1% are more than 1 mm here |
| Chiwawa, 90 m, a year | -0.879 | -1.000 | none, 0.1% are more than 1 mm here |

The report finds the 1 mm in each of them, 0.999 to 1.001 mm.

In the storm that takes the check of the precipitation. The balance of the
fourth copy adds up, within 0.07 mm, with what DHSVM says came in, and nothing
in it tells whether another storm came in or water is lost. So this check is
not passed there, and says how much is lost if the case is right. In a year of
Camp Branch or of Chiwawa 1 mm is less than the 0.1% that are allowed, and both
checks are passed.

The fourth copy loses its water in the last step for a reason. In a first trial
it was the tenth, and on the 5 m of the week only 0.50 mm of the 1 mm were
missing at the end. Where the soil below the roots holds less than its field
capacity and has water to give to the next cells, DHSVM fills it up again and
so makes water (`DistributeSatflow.c:112-119`, source; seen by hand).

## How large it gets

Cane Creek once more, by the balance that DHSVM keeps for each step (by hand):

| cells | how many | the run | mass error on the way, mm |
|---|---|---|---|
| 30 m | 21,675 | a month | 0.0 to 1.3 |
| 10 m | 195,224 | a month | -6.7 to 2.7 |
| 10 m | 195,232 | a year | -7.7 to 4.9 (`quick_start_2026_12_30.md`) |
| 5 m | 781,043 | a week | -24.6 to 11.7 |
| 5 m | 781,043 | a year | -44.2 to 11.1 |

It grows with the cells and with the water in their soil and not with the time.
What rounding can make at most is several times as much, 9.8 mm for the month
on 30 m. So it is no limit to go by: the report uses it only where a state is
missing.

At the end of the year on 5 m DHSVM says 4.467 mm, 0.3% of the precipitation.
So on a fine grid a longer run is no help: this one would not have been passed
either. Its sums are off by 18.748 mm at the start, by 22.731 mm at the end and
by -0.496 mm for the precipitation, and the report leaves -0.012 mm. The second
copy of DHSVM, whose sums of the water in the basin are exact, says 0.480 mm,
and the report leaves the same of it. Its flow and its states are the same,
byte for byte.

## What is left

DHSVM has other numbers in 4 bytes too, and turns the moisture of each layer
into a depth of water and back in every step (`EvapoTranspiration.c:162-171`,
section 4 of PLAN.md). That is no error of a sum, and it stays in what is left.
It was looked at in 163 finished runs of this task and the ones before, with
2,870 to 781,043 cells and between one day and three years (by hand). The two
sums that the report makes of the water in the basin are those that DHSVM
printed, to the last digit, so it knows the rounding in each of these runs.
With the precipitation of the case, which 52 of them still have, at most
0.001 mm are left in the 34 runs of 30 days or less, 0.02 mm in a year, and
0.21 mm in three hourly years. All 163 are within the limit now. Three were not
before, and those are the runs on Cane Creek.

The review of #100 looked with a DHSVM of its own, which writes each of these
sums in double precision beside the one it has. It lost or made water in 26
ways, on 30, 5 and 3 m: in the soil, on the trees or as rain, all at once or a
little in every step. The 24 that are above the limit are all told by one of
the two checks, and the other two are 0.45 mm. The sums that the report makes
were those that DHSVM printed for 450 inputs that were changed at random, for
43 finished runs and with 2,169,146 cells of 3 m. In ten days of July on 3 m
DHSVM has 0.4% more precipitation than the case for its rounding, and 0.011 mm
are left.

Another compiler rounds in another way. So the month on 30 m was run by DHSVM
from five other builds (by hand): GCC 13 and Clang 18 with the fused
multiply-add of newer processors, both with `-ffast-math` as well, and GCC with
the x87 unit. The mass error is 0.984 to 1.048 mm, and the report leaves 0.001
mm at most of each. The review of #100 found the same on 5 and 3 m, with the
fused multiply-add and with `-ffast-math`.

## The tests

- The report's own tests have each of the cases above, those of the page and
  those of the first page, and a balance whose number is none. 73 came with
  the first form of the code, 29 after the review of #100 and 2 after that of
  #102.
- About 100 deliberate mistakes in the new code, one at a time. The tests did
  not notice seven of them at first. One makes no difference in practice, and
  the other six have a test now (by hand). The review of #100 made 146 of its
  own and found seven more places without a test. Each has one now. Of 71
  mistakes in what changed after it, five were not noticed at first. One makes
  no difference, one was in a line that is gone, and the other three have a
  test now (by hand). The review of #102 made 82 more, and four were not
  noticed. One makes no difference, two change a number by 0.0014 mm at most,
  and the last was about a balance without the line of the precipitation, which
  has two tests now. Of 13 in what changed after that one was not noticed at
  first, and it is now (by hand).
- The report was asked about 438 finished runs before and after that change (by
  hand). No run of DHSVM as it is, with the weather of its own case, has
  another word now. The review of #102 asked it about 416 finished runs too,
  and one has another word, that with another storm. Of 120,000 balances made
  at random some went from passed or not passed to not done, and none the other
  way.
- Three more mistakes are made in the acceptance of T19: 5 mm that are lost
  while all lines add up, a last state that is not there, and one that is that
  of the start. The first page tells all three (`check_report_2026_12_29.md`).
- `report_again.py` makes both sums again from the states, the maps and the
  weather, by code of its own, and compares the check, the sentences and the
  first water of each page. It says the same as the report of 18 storms on 5 m
  with other rain, another DHSVM or water that is lost (by hand). At first it
  stopped on 5 m at wader's answer (review of #102). wader names the 20 places
  where most water stays on the ground and only counts the others, 401 there.
  It takes the sum of all from wader now, 248,509 cells, and that is what the
  build says.

## What this does not show

- More than 2.2 million cells, a processor that is not of the kind x86, or
  another version of DHSVM. The public one of 2026-12-19, `22a4881`, has the
  same source (review of #100).
- How far the sums of what evaporates and of what runs into the channels are
  off. No file has these for each cell. With them in double precision as well
  the balance of the six runs changes by 0.001 mm at most, and in seven runs of
  the review of #100 they were off by 0.009 and 0.0005 mm at most. In the year
  on 5 m 0.012 mm are left in all.
- Water that is lost and is less than the limit. Neither the report nor
  `t24_mass_error.py` of the user guide sees it, and nor does anybody who reads
  DHSVM's own number.
- A run whose first or last state is not there. DHSVM writes the last one if
  `output.state_at_end` is not turned off.
