# Chiwawa flows with the package's networks (T11), 2026-12-26

DHSVM-PNNL `e6f333d`, wader `8f14c04` (runs the case), pyflwdir 0.6.0, GRASS
8.3.2. Script: `scripts/acceptance/t11_chiwawa_flows.py`; tables in
`chiwawa_flows_2026_12_26/`.

`casewright` is the name that Forktail had until January 1, 2027.

PNNL's Chiwawa case, 1970-10-01 to 1971-10-01, once with PNNL's own network
and once with each network below. Only the three stream files and
`Channel.State` change; PNNL's mask, soil and vegetation stay. The first five
days are dropped. The interior reaches are matched by cell overlap. All five
runs ended with status 0 and a mass error below 0.04 mm.

Added on 2026-12-27: the sections from "Single months" to "Water that reaches
no channel", and the tables they name. For them the script runs every network
twice. All ten runs were made from the start, with wader `ecd5ca3`;
`networks.csv` and `flow_bias.csv` came out byte for byte as they were, and
every run ended with status 0 and a mass error below 0.04 mm.

Later on 2026-12-27 the code that follows DHSVM's directions moved from
`scripts/acceptance/dhsvm_directions.py` into the package
(`casewright.dhsvm.directions`, issue #58). All ten runs were made from the
start once more with it, and the nine tables came out byte for byte as they
were.

## The networks

| | pyflwdir | GRASS |
|---|---|---|
| outlets | 1, at (418, 262) | 1, at (418, 262) |
| reaches (PNNL: 494) | 506 | 353 |
| channel cells | 4,113 | 3,660 |
| drainage area at the four points, km2 | 446.0, 258.6, 113.3, 29.7 | 445.8, 257.3, 112.5, 31.0 |
| reaches with the smallest slope, 1e-4 | 24 | 9 |

Slope, width, bank height and Manning's n follow T09, with the Pacific
Mountain System relation.

## Accepted: cut depth 0.95 x soil depth

Difference in flow volume from the run on PNNL's network, %:

| point | pyflwdir, year | pyflwdir, Nov-Mar | GRASS, year | GRASS, Nov-Mar | limit |
|---|---|---|---|---|---|
| outlet | +0.15 | +2.14 | -1.17 | +1.75 | 5 |
| 259 km2 | -0.07 | +1.36 | -1.01 | +0.72 | 5 |
| 113 km2 | +0.11 | +0.33 | -0.06 | +0.79 | 5 |
| 30 km2 | -0.08 | +0.60 | +3.82 | +3.67 | 10 |

Every value is within its limit, with both engines. Nash-Sutcliffe efficiency
against the reference run is 0.995 or more. At the 30 km2 point the GRASS
reach drains 31.0 km2 and the pyflwdir reach 29.7 km2, which may explain most
of the 3.8%.

## The other choice, without a limit: cut depth from the bank height

| point | pyflwdir, year | pyflwdir, Nov-Mar | GRASS, year | GRASS, Nov-Mar |
|---|---|---|---|---|
| outlet | -0.29 | -7.05 | -1.54 | -6.23 |
| 259 km2 | -0.41 | -6.91 | -1.27 | -6.26 |
| 113 km2 | -0.10 | -6.04 | -0.19 | -4.00 |
| 30 km2 | -0.33 | -9.17 | +3.57 | -5.54 |

The bank height is capped at 0.95 x soil depth. The median cut depth falls from
1.30 to 0.29 m (pyflwdir) and from 1.44 to 0.33 m (GRASS). The year hardly
changes; winter flow drops by 4 to 9%. The size agrees with the -7.0 and -7.3%
reported in the review of #33.

## Single months

`flow_bias_monthly.csv` has the difference from the run on PNNL's network for
each month. A month is that of the time stamp, which marks the start of a
step; October is without its first five days. The largest difference of each
point in the first pass, %:

| point | 0.95 x soil depth | bank height |
|---|---|---|
| outlet | +5.03, October 1970, GRASS | -10.63, March 1971, pyflwdir |
| 259 km2 | +3.41, October 1970, GRASS | -11.43, March 1971, pyflwdir |
| 113 km2 | +3.01, October 1970, GRASS | -10.08, March 1971, pyflwdir |
| 30 km2 | +5.96, May 1971, GRASS | -16.87, March 1971, pyflwdir |

With 0.95 x soil depth every month of both engines lies between -3.66 and
+5.96%. The October differences belong to the start of the run: in the second
pass (next section) October differs at the outlet by +0.14% with pyflwdir and
by -0.89% with GRASS. The May difference at the 30 km2 point stays (+5.91%).

With the bank height, January to March are 4.3 to 16.9% lower and April is
0.3 to 13.5% higher.

## A second pass, from each run's own state

PNNL's input file writes no model state. The script sets `Number of Model
States = 1` and `State Date 1 = 10/01/1971-00`, copies the four state files
that a run writes at its end (channels, interception, snow, soil) under the
start date, and runs the same year again from them. Writing the state does not
change a run: the table of the first pass is byte for byte the one of
2026-12-26.

The second pass against the first on PNNL's own network (`initial_state.csv`),
%:

| point | year | Nov-Mar | Nov-Mar in % of the year, first pass | second pass |
|---|---|---|---|---|
| outlet | +6.60 | +68.11 | 3.66 | 5.77 |
| 259 km2 | +6.91 | +64.37 | 3.68 | 5.66 |
| 113 km2 | +6.55 | +63.99 | 3.60 | 5.54 |
| 30 km2 | +8.68 | +75.49 | 3.57 | 5.77 |

The four networks of the package change alike: +6.4 to +8.8% for the year and
+62 to +86% for November to March. So PNNL's initial state is far from the
state that the model reaches by itself, and winter flow depends on it more
than on anything else in this record.

The second pass is another start, not an equilibrium. On PNNL's network the
basin holds 392.8 mm of water at the start of the first pass and 490.0 mm at
the start of the second (`water_balance.csv`). Soil moisture ends both passes
at 344 mm, but the snow that is left at the end grows from 138.0 to 195.5 mm,
so a third pass would start with more water again.

Each network against PNNL's network in the second pass
(`flow_bias_passes.csv`). Cut depth 0.95 x soil depth, %:

| point | pyflwdir, year | pyflwdir, Nov-Mar | GRASS, year | GRASS, Nov-Mar | limit |
|---|---|---|---|---|---|
| outlet | 0.00 | -0.11 | -1.33 | -1.22 | 5 |
| 259 km2 | -0.19 | -0.07 | -1.07 | -0.63 | 5 |
| 113 km2 | +0.06 | -0.12 | -0.07 | +0.08 | 5 |
| 30 km2 | -0.16 | -0.29 | +3.80 | +4.21 | 10 |

Every value is within its limit again, and the Nash-Sutcliffe efficiency is
0.995 or more. The exit status of the script now covers both passes.

Cut depth from the bank height, %:

| point | pyflwdir, year | pyflwdir, Nov-Mar | GRASS, year | GRASS, Nov-Mar |
|---|---|---|---|---|
| outlet | -0.16 | -4.33 | -1.46 | -4.89 |
| 259 km2 | -0.29 | -3.87 | -1.16 | -3.88 |
| 113 km2 | 0.00 | -3.17 | -0.11 | -2.39 |
| 30 km2 | -0.23 | -4.87 | +3.72 | -0.09 |

## The two cut depths on the same network

`cut_depth_rules.csv` compares the bank height with 0.95 x soil depth on the
same network and in the same pass, so that only the cut depth differs. Flow
from November to March, %; in brackets the same difference in % of the year's
volume:

| point | pyflwdir, first pass | second pass | GRASS, first pass | second pass |
|---|---|---|---|---|
| outlet | -9.00 (-0.336) | -4.23 (-0.244) | -7.85 (-0.296) | -3.72 (-0.215) |
| 259 km2 | -8.16 (-0.305) | -3.81 (-0.216) | -6.93 (-0.260) | -3.27 (-0.186) |
| 113 km2 | -6.35 (-0.229) | -3.05 (-0.169) | -4.76 (-0.173) | -2.46 (-0.137) |
| 30 km2 | -9.71 (-0.349) | -4.59 (-0.264) | -8.89 (-0.317) | -4.12 (-0.239) |

From PNNL's state the bank height lowers winter flow by 4.8 to 9.7%, from the
run's own state by 2.5 to 4.6%. Winter carries little of the year, 3.7% at the
outlet in the first pass and 5.8% in the second, so this is 0.17 to 0.35% and
0.14 to 0.26% of the year's volume. The year itself changes by -0.13 to -0.44%
and by -0.04 to -0.15%.

Against the run on PNNL's network, as in the tables further up, the winter
differences of the bank height are -0.14 to -0.33% of the year in the first
pass (`flow_bias_passes.csv`, column `nov_mar_of_year_pct`).

## The placeholder cut depth alone

The earlier pipeline wrote the placeholder cut depth of its class table, 0.03
to 0.10 m. The record of 2026-12-25 has two runs on one network that differ
only in the cut depth: `outlet` with the placeholder and `cut` with 0.95 x
soil depth (`chiwawa_ef5_2026_12_25/flow_bias.csv`, each against the run on
PNNL's network). `cut_depth_placeholder.csv` sets the first against the
second, 100 x ((100 + a) / (100 + b) - 1), from the two decimals of that
record. No run was made for it. %:

| point | year | Nov-Mar |
|---|---|---|
| outlet | -0.45 | -8.72 |
| 259 km2 | -0.31 | -7.67 |
| 113 km2 | -0.15 | -5.47 |
| 30 km2 | -0.24 | -9.51 |

## Water that reaches no channel

DHSVM reads no flow directions. It takes them from the DEM, for the water on
the ground and, with `Gradient = TOPOGRAPHY` as here, for the water in the
soil (source: `RouteSubSurface.c:176-181`). With eight routing neighbours a
cell gives all its surface water, in one time step, to the neighbour with the
largest drop, and a rise of less than 0.001 counts as a drop of zero (source:
`SlopeAspect.c:178-227`, `RouteSurface.c:61-114`). Only a cell with a channel
hands the water on to the channel (source: `DHSVMChannel.c:240-251`). A path
that only goes down cannot come back, so a loop needs a cell whose water goes
to a cell that is not lower: on a flat, cells pass the water round, and it
stays there unless one of them has a channel. The source says that the DEM is
to be filled first, and that a "flat area will confuse the model"
(`SlopeAspect.c:179-181`).

PNNL's DEM has such cells: 847 of the 55,046 cells of the mask give their
water to a cell that is not lower (the script prints the count).
`casewright.dhsvm.directions` follows DHSVM's directions on PNNL's DEM and
mask without running the model, and counts the cells from which they lead to
no channel cell of a network. The runs show the water standing where
it says (`standing_water.csv`):

| | PNNL's network | pyflwdir | GRASS |
|---|---|---|---|
| cells from which the directions lead to no channel cell | 147 | 234 | 1,000 |
| their area, km2 | 1.19 | 1.90 | 8.10 |
| in % of the basin | 0.27 | 0.43 | 1.82 |
| loops in which their paths end | 6 | 8 | 12 |
| cells of these loops | 13 | 18 | 26 |
| cells with more than 0.1 m of water at the end of a run | 13 | 18 | 26 |
| water on the ground, mm over the basin, at the start of the first pass | 57.9 | 57.9 | 57.9 |
| at the end of the first pass | 7.6 | 15.9 | 48.2 |
| at the end of the second pass | 10.5 | 20.9 | 69.6 |
| of that in the cells of the loops, % | 98.6 and 99.0 | 99.4 and 99.5 | 99.7 and 99.8 |
| deepest cell at the end of the first and of the second pass, m | 206 and 233 | 393 and 430 | 556 and 741 |

The count from the DEM and the count from the runs are the same for every
network in both passes, and the cut depth changes neither. PNNL's own case has
the fault as well: its network leaves 0.27% of the basin without a way to a
channel, and its initial state holds 57.9 mm of water on the ground.

What it costs in flow, in the second pass (`water_balance.csv`): the GRASS
network passes 1,310.5 mm to its channels and PNNL's 1,328.1 mm, which is
17.6 mm or 1.33% less. 18.4 mm more stays on the ground (21.4 against 2.9 mm
in the year), and 0.8 mm less evaporates. That matches the -1.33% of the year
at the outlet in the table of the second pass. With pyflwdir 2.0 mm more stays
on the ground and 2.0 mm less evaporates, and the year at the outlet differs
by 0.00%.

The limits of T11 are met with this water missing. But the networks of this
package leave more of the basin without a way to a channel than PNNL's does,
that of GRASS most. DHSVM gives no message: every run ended with status 0 and
a mass error below 0.04 mm. On Camp Branch the count is 0 cells for the
networks of T09 (`channels_2026_12_26.md`).

When these runs were made the package did not check this. With issue #58 it
does: `casewright build` follows DHSVM's directions on the DEM of a case that
is for DHSVM and stops where they lead to no channel cell. The DEM stays as it
is, and the user repairs it. On this DEM the build stops, with 234 cells for
pyflwdir and 997 for GRASS in the basins that it derives itself
(`stranded_water_2026_12_27.md`).

## What this does not show

The reference is another model run, not a gauge. PNNL's network has a cut
depth of 0.95 x soil depth in 85% of its channel cells, so agreement with it
does not say that this value is closer to real channels (PLAN.md 3.3). It is
one basin, one year and PNNL's soil depth. Both passes start from a state
that is not an equilibrium. In every run 0.3 to 1.8% of the basin has no way
to a channel, the reference included, so the volumes compared are those of
the rest.
