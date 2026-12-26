# Chiwawa flows with the package's networks (T11), 2026-12-26

DHSVM-PNNL `e6f333d`, wader `8f14c04` (runs the case), pyflwdir 0.6.0, GRASS
8.3.2. Script: `scripts/acceptance/t11_chiwawa_flows.py`; tables in
`chiwawa_flows_2026_12_26/`.

PNNL's Chiwawa case, 1970-10-01 to 1971-10-01, once with PNNL's own network
and once with each network below. Only the three stream files and
`Channel.State` change; PNNL's mask, soil and vegetation stay. The first five
days are dropped. The interior reaches are matched by cell overlap. All five
runs ended with status 0 and a mass error below 0.04 mm.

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

## What this does not show

The reference is another model run, not a gauge. PNNL's network has a cut
depth of 0.95 x soil depth in 85% of its channel cells, so agreement with it
does not say that this value is closer to real channels (PLAN.md 3.3). It is
one basin, one year and PNNL's soil depth.
