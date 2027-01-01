# What DHSVM makes of a soil that is too dry in a state file, 2026-12-28

DHSVM-PNNL `e6f333d`, wader `ecd5ca3` (runs PNNL's Chiwawa case). Script:
`scripts/acceptance/soil_state.py`, about 4 minutes; tables in
`soil_state_2026_12_28/`.

`casewright` is the name that Forktail had until January 1, 2027.

## What was wrong

PLAN.md, in sections 4 and 7, and `soil_2026_12_27.md` said that DHSVM raises
the moisture of the layer under the root zones to field capacity when it reads
a state. It does not. A review found this on 2026-12-28, and the source and
the runs below confirm it. The sentences are corrected. No number depended on
them: all of them come from runs, in which DHSVM did what it does.

## What the source does

`InitModelState.c:318-337` changes what it reads from `Soil.State`:

- *The root zones.* A number below 0 becomes 0, and then one below the wilting
  point of the lowest root zone becomes that wilting point.
- *The layer under them.* A number below 0 becomes 0. The next lines compare
  it with `FCap[i]` where `i` is the number of layers, and mean to raise it to
  field capacity. But the array has values for the layers alone, at 0 to `i` -
  1 (`InitTerrainMaps.c:396-397`; 355-357 with a map of field capacity). It was
  made by `calloc` with room for more numbers (332-333), so the place `i` holds
  0. The comparison never changes anything.

This matters because the water table is at the bottom of the soil as long as
this layer holds less than field capacity (`WaterTableDepth.c:128-133`), and a
cell gives water to the next one only where the water table is above the
bottom (`RouteSubSurface.c:197-221`). Such a cell has to fill up first.

## The state of PNNL's example

`Soil.State.10.01.1970.00.00.00.bin` has these cells among the 55,046 of the
basin, where the soil has a wilting point of 0.067, a field capacity of 0.168
and a porosity of 0.47 in every layer (`moisture.csv`):

|  | least | most | below 0 | below the wilting point | below field capacity | above porosity |
|---|---|---|---|---|---|---|
| root zone 1 | 0.048 | 0.515 | 0 | 8,284 | 28,842 | 407 |
| root zone 2 | 0.044 | 0.515 | 0 | 10,782 | 45,694 | 466 |
| root zone 3 | 0.045 | 0.515 | 0 | 8,173 | 40,041 | 609 |
| under the root zones | -548.445 | 0.515 | 3,130 | 9,980 | 12,110 | 942 |
| under the root zones, after the year | 0.056 | 0.470 | 0 | 1 | 5 | 0 |

Water stands on the ground, too: 57.9 mm as a mean of the basin, or 25.8
million m3. Of this, 99.9% is in 34 cells, up to 433 m deep
(`water_on_the_ground.csv`).

## Four runs of its year

They start from that state, and from the same with other numbers in the layer
under the root zones (`runs.csv`):

| in that layer | cells changed | more water at the start, mm | more into the channels in the year, mm | files that differ, of 10 | mass error, mm |
|---|---|---|---|---|---|
| as it is |  |  |  |  | -0.035 |
| below 0 set to 0 | 3,130 | 0.0 | 0.0 | 0 | -0.035 |
| below 0 set to field capacity | 3,130 | 7.5 | 7.5 | 9 | -0.033 |
| below field capacity set to it | 12,110 | 19.6 | 19.5 | 9 | -0.018 |

DHSVM writes the same bytes with 0 in place of the numbers below 0, and others
with field capacity there. So 0 is what it takes. The water that is missing
comes off the flow of the same year, nearly all of it. The change of the flow
without the first five days, in %, at the outlet and at the three interior
reaches of the other records (`flow_change.csv`):

| in that layer | at | year | November to March | low-flow day | highest 1% of the steps | daily NSE |
|---|---|---|---|---|---|---|
| below 0 set to field capacity | outlet | +0.60 | +3.09 | +2.10 | +0.57 | 0.9999 |
| below 0 set to field capacity | p250 | +0.88 | +4.33 | +4.99 | +0.98 | 0.9999 |
| below 0 set to field capacity | p110 | +0.81 | +6.26 | +6.37 | +0.65 | 0.9999 |
| below 0 set to field capacity | p30 | +1.17 | +2.95 | +6.85 | +1.18 | 0.9997 |
| below field capacity set to it | outlet | +1.57 | +5.97 | +4.50 | +1.53 | 0.9997 |
| below field capacity set to it | p250 | +2.27 | +7.91 | +10.94 | +2.61 | 0.9991 |
| below field capacity set to it | p110 | +2.53 | +11.18 | +14.99 | +2.55 | 0.9990 |
| below field capacity set to it | p30 | +3.13 | +7.14 | +17.04 | +3.14 | 0.9977 |

## What follows

- A run from PNNL's state starts with 19.6 mm too little under the root zones.
  After the year the layer is full in all but 5 cells. T18 compares runs from
  their own states after a full year, so this does not touch it.
- The cold start of this package has field capacity in this layer
  (`casewright.dhsvm.states`), and the runs that start cold are not touched.
- `casewright build` takes over a given state as it is. Until this day it told
  where a layer holds more water than its pores, and nothing of a layer that
  holds too little. Now it tells that too. Of this state it says the numbers
  above (`said_by_the_build.csv`):
  - in 942 of the 55046 cells of the basin the given state has more water in a
    soil layer than its pores hold;
  - in 3130 of the 55046 cells of the basin the given state has less than no
    water in the soil, down to -548.4 m3/m3;
  - in 12110 of the 55046 cells of the basin the given state has less water
    than field capacity in the soil below the layers, 19.6 mm over the basin.
