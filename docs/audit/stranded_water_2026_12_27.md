# Water that reaches no channel in DHSVM: the check of `casewright build` (issue #58), 2026-12-27

DHSVM-PNNL `e6f333d`, wader `ecd5ca3` (runs the Chiwawa case), pyflwdir 0.6.0,
GRASS 8.3.2. Script: `scripts/acceptance/stranded_water.py`, 15 seconds;
tables in `stranded_water_2026_12_27/`. The model runs behind it are those of
`t11_chiwawa_flows.py` and `t09_camp_branch_flows.py`. Changed on the same day
after a review: the limit and the record in the case, see "What the review
changed".

`casewright` is the name that Forktail had until January 1, 2027.

## The fault and the decision

DHSVM reads no flow directions. It takes them from the DEM, and where they
lead from a cell to no channel cell, the water of that cell stays on the
ground. DHSVM gives no message and ends with status 0. The source lines and
the runs that show it are in `chiwawa_flows_2026_12_26.md`, section "Water
that reaches no channel": on PNNL's Chiwawa DEM 0.27% of the basin has no way
to a channel with PNNL's own network, 0.43% with the network of pyflwdir and
1.82% with that of GRASS, and in the second pass of T11 the channels of the
GRASS network get 1.33% less water in the year than PNNL's.

The maintainer decided on 2026-12-27 (issue #58) that the package checks this
and changes no DEM. DHSVM gets the original DEM, as AGENTS.md says. Where
water would reach no channel the build stops, and the user repairs the DEM.

## What the build does

`casewright build` runs the check when `dhsvm` is among the models of the
configuration, after the basin and the network are made and before anything
is written (`src/casewright/cli.py`, `src/casewright/dhsvm/directions.py`).

- For every cell of the basin mask it finds the neighbour that takes the
  cell's water in DHSVM with eight routing neighbours: the one with the
  largest drop per distance, the first of equals in DHSVM's order. A rise of
  less than 0.001 counts as level, a pit gives to its lowest neighbour, and
  neighbours outside the mask do not count. Elevations and drops are 4-byte
  numbers, as in DHSVM (source: `SlopeAspect.c:178-227`, `282-308`,
  `globals.c:16-17`).
- A neighbour at exactly 0 m is passed over, except by a pit. DHSVM gives the
  neighbours outside the basin the value that the mask has there, 0, and knows
  them by that elevation (source: `SlopeAspect.c:187`, `264`). So a cell of
  the basin at 0 m, which a coastal DEM can have, is taken for one outside.
- It follows these directions from every cell. A path ends at a channel cell
  of the network, or in a loop of cells that pass the water round (source:
  `RouteSurface.c:61-114`, `DHSVMChannel.c:240-251`). Each loop is a place
  where water would collect.
- Without such a loop the build says so in a note. With one it stops with
  exit status 1 and writes nothing. The message names the number of cells,
  their share of the basin, and the places: for each, the coordinates of one
  cell of the loop, the cells whose water ends there and the cells of the
  loop. The places with the most cells come first, ten at most.
- `routing.max_stranded_share` lets the build go on up to a share of the
  basin's cells. The default is 0: any such cell stops the build. The message
  names the least share that is enough for the case, and with a limit that is
  enough the same lines are among the notes of the build.
- The manifest of the case has what was counted, under `checks`,
  `dhsvm.stranded_water`: the cells of the basin, those without a way to a
  channel, their share, and every place, not ten at most, with its
  coordinates, its cells and the cells of its loop. A case that was checked
  and has no such cell holds zeros and an empty list. The limit is among the
  parameters.

A case that is not for DHSVM is not checked, and its manifest has no such
entry: EF5 reads flow directions.

## What it says on the two basins

Chiwawa is PNNL's DEM with the outline of PNNL's mask as the basin polygon
and channels from 405,000 m2. Camp Branch is the test fixture with channels
from 47,571.5 m2. `build_check.csv`:

| basin | engine | basin cells | channel cells | cells without a way to a channel | share | places | cells of the loops | the build |
|---|---|---|---|---|---|---|---|---|
| Chiwawa | pyflwdir | 55,056 | 4,113 | 234 | 0.43% | 8 | 18 | stops |
| Chiwawa | GRASS | 55,033 | 3,660 | 997 | 1.81% | 12 | 26 | stops |
| Camp Branch | pyflwdir | 4,276 | 284 | 0 | | | | writes the case |
| Camp Branch | GRASS | 4,297 | 244 | 0 | | | | writes the case |

The last column is for the default limit. With others on Chiwawa:

| engine | share | 0 | 0.005 | the least that the message names | 0.0001 less | 0.02 |
|---|---|---|---|---|---|---|
| pyflwdir | 0.43% | stops | goes on | 0.0043: goes on | stops | |
| GRASS | 1.81% | stops | stops | 0.0182: goes on | stops | goes on |

**A limit of 0.005 lets the network of pyflwdir pass on this DEM and not that
of GRASS.** T18 runs both engines, so on Chiwawa it needs 0.0182 or more, such
as 0.02, for GRASS, and gives the count of each next to its flows.

A case that is written ends the build with exit status 0. Its notes have the
count and the places, and its manifest has them all (`places.csv`, 8 for
pyflwdir and 12 for GRASS). The script counts them again in the files of the
written case with a second version of the rule, the one of
`tests/test_dhsvm_directions.py` that works out one cell at a time: the same
cells, the same places and the same loops on both basins with both engines.

What a user sees, here for Chiwawa with pyflwdir (`build_messages.txt` has
all of them):

```
casewright: DHSVM would leave water on the ground:
  - from 234 of the 55056 basin cells (0.43%) DHSVM's own flow directions, which it takes from the DEM, lead to no channel cell; their water would stay on the ground, in 8 places
  - x 660863.6 y 5314277.1: 85 cells; the water goes round in 3 of them
  - x 671033.6 y 5306087.1: 52 cells; the water goes round in 2 of them
  - x 665183.6 y 5314367.1: 39 cells; the water goes round in 2 of them
  - x 660323.6 y 5315897.1: 21 cells; the water goes round in 2 of them
  - x 668783.6 y 5305277.1: 12 cells; the water goes round in 2 of them
  - x 668603.6 y 5305187.1: 11 cells; the water goes round in 2 of them
  - x 670313.6 y 5305097.1: 8 cells; the water goes round in 3 of them
  - x 668693.6 y 5305637.1: 6 cells; the water goes round in 2 of them
repair the DEM at these places, so that the water finds a way down to a channel, or raise routing.max_stranded_share from 0 to 0.0043 or more to go on anyway
```

The build counts in the basin that it derives from the polygon, with the
channels inside it. The flow runs of T11 keep PNNL's mask of 55,046 cells
instead. That is why GRASS has 997 cells here and 1,000 there; pyflwdir has
234 in both.

## How the check itself was checked

- **Against the source, cell by cell.** The tests hold a second version of
  the rule, written one cell at a time as `SlopeAspect.c` does it. On twelve
  random DEMs with ties, flats, pits and rises below 0.001, half of them
  around the elevation 0, on masks with holes, both give the same neighbour
  for every cell (`tests/test_dhsvm_directions.py`). The cases worked out by
  hand are there too: a level bench on a slope, where 14 cells lose their
  water to a loop of 3, none once a cell of the loop has a channel, and 12
  with a channel beside it.
- **Against the model.** The runs of T11 and T09 use the same code. On
  Chiwawa it finds loops of 13, 18 and 26 cells for the three networks, and
  at the end of every run exactly 13, 18 and 26 cells hold more than 0.1 m of
  water; the cells of the loops hold 98.6 to 99.8% of all water on the ground
  (run: `chiwawa_flows_2026_12_26/standing_water.csv`). On Camp Branch it
  finds no loop, and 1.0 to 1.2 mm are left on the ground and the canopy
  after three years (run: `channels_2026_12_26/standing_water.csv`).
- **After the move into the package.** The code was
  `scripts/acceptance/dhsvm_directions.py` until this change. Both scripts
  were run again from the start with the package's code, ten DHSVM runs on
  Chiwawa and six on Camp Branch: the nine tables of
  `chiwawa_flows_2026_12_26/` and the four that `t09_camp_branch_flows.py`
  writes to `channels_2026_12_26/` came out byte for byte as they were, with
  147, 234 and 1,000 cells on Chiwawa and 0 on Camp Branch. Every run ended
  with status 0, with a mass error below 0.04 mm on Chiwawa and below 0.08 mm
  on Camp Branch. The rule about 0 m was added after these runs. Neither DEM
  has a cell at 0 m (the lowest of the two basins are at 643 and 827 m), and
  every cell has the same neighbour with that rule as without it.

## What the review changed

The first version of this check had a switch, `routing.on_stranded_water`,
with `stop` and `report`. A review of the pull request found two faults, and
both are there in its code (commit `3ba8534`):

- **The case did not say what was let through.** With `report` the manifest
  held the word `report` and nothing else. The 234 and 997 cells of Chiwawa
  were in the notes on the screen only, so nobody who gets such a case could
  tell how much of the basin gives no water, or where.
- **`report` let any amount through.** In the valley of the tests with a level
  shelf over most of its eastern side (rows 2 to 18 and columns 9 to 14 at one
  height) the build wrote a case in which 64 of the 300 cells, 21%, had no way
  to a channel. And whoever set it for the 0.43% of one network would not have
  been stopped by the 1.81% of the other.

The switch is gone; it was in no release. A configuration that has it gets an
error for an unknown key. The tests that hold the new behaviour fail on
`3ba8534`.

## What this does not show

- The check holds for `Routing Neighbors = 8`, which both present input
  files set. With 4, DHSVM's default (source: `InitConstants.c:102`), a cell
  splits its water between at most two neighbours (source:
  `SlopeAspect.c:135-177`); that was not looked at (open). The input that T16
  writes has to set 8.
- A vegetation class with an impervious fraction sends that part of a cell's
  runoff straight to the cell that the file under `Impervious Surface Routing
  File` names for it, meant to be the nearest one with a channel (source:
  `RouteSurface.c:74-86`, `InitNetwork.c:159-190`). Of such cells less water
  stays than the count suggests. The present input files of both basins have
  one class, without an impervious fraction.
- It follows the directions that DHSVM takes from the DEM. The water on the
  ground always follows them. The water in the soil does so with `Gradient =
  TOPOGRAPHY` (source: `RouteSubSurface.c:176-181`); with `WATERTABLE` it
  follows the water table (source: `RouteSubSurface.c:167-168`), which was
  not looked at (open).
- How a user repairs a DEM was not tried in this repository (open). What a
  repair has to reach follows from the rule: at every place, one cell of the
  loop gets a channel, or the DEM falls from the loop to a channel. A filled
  DEM does not pass for that alone: a fill leaves flats, and on a flat the
  rule can lead round. In a trial for issue #58, which is not in the
  repository, a fill changed no cell of PNNL's Chiwawa DEM, and that DEM
  stops the build.
- The cost in flow is known between model runs only, not against a gauge.
