# Vegetation classes and their values (T14), 2026-12-27

DHSVM-PNNL `e6f333d`, wader `ecd5ca3`. Script:
`scripts/acceptance/t14_vegetation.py`; tables in `vegetation_2026_12_27/`.
Issue #54; the design is in PLAN.md 2.8.

`casewright` is the name that Forktail had until January 1, 2027.

The two cases are those of `soil_2026_12_27.md`, each with all it has now:
PNNL's Chiwawa case, one year from 1970-10-01 in 3-hour steps, 55,046 basin
cells; and the calibrated Camp Branch case, 2016 to 2018 in hourly steps,
4,334 basin cells. Both have one vegetation class, `Dry1`, with an overstory
and an understory. On Chiwawa the overstory covers 15% of a cell and is 2.5 m
high, over an understory of 0.5 m; on Camp Branch it covers 95% and is 20 m
high, over 1.5 m.

Only the vegetation class map and the section `[VEGETATION]` come from this
package. They are made from the `vegetation` section of a configuration, as
`casewright build` makes them, on the grid and with the basin mask of the
DHSVM input.

## The present vegetation through the package: accepted

The configuration gives the values of the INPUT file under
`vegetation.classes`.

| | Chiwawa | Camp Branch |
|---|---|---|
| the 28 lines of the class that the package writes, as DHSVM holds them (4-byte floats, or text) | the same | the same |
| class map from `map: uniform` | the present map, byte for byte; 127,500 cells | the present map; 6,068 cells |
| class map from `map: file`, a raster with the class in the basin and no data outside it | the present map; 72,454 cells outside the basin took the nearest class, none inside | the present map; 1,734 cells outside, none inside |
| wader `DHSVM-MAP-001` and `DHSVM-MAP-002` | pass, no finding | pass, no finding |
| the output files of DHSVM | all ten the same, byte for byte; four of them are the state at the end | all six the same, byte for byte |

The INPUT files have eight more lines for the class. Seven are keys that
DHSVM does not read with the options of these cases: `Hemi Fract Coverage`,
`Clumping Factor`, `Leaf Angle A`, `Leaf Angle B`, `Scattering Parameter`,
`Detention Fraction` and `Detention Decay` (PLAN.md, section 4). The eighth,
`Canopy Gap Diameter`, is not a key of DHSVM at all. The package writes none
of them, and the equal output shows that they had no effect.

wader has 14 rules for these inputs. All pass on Camp Branch. On Chiwawa
`DHSVM-NET-013` gives one warning, about PNNL's own network file, which this
task does not touch (`wader.csv`).

## Several classes: accepted

Both cases have one class, so tables with two and four were run as well
(`class_maps.csv`). Three class rasters give each quarter of the grid a
number of its own, and one gives the two halves theirs.

| the classes | compared with | the output files of DHSVM |
|---|---|---|
| `same`: four classes, one in each quarter, all with the present values | the present input | the same, byte for byte, on both basins |
| `kinds`: both canopy layers, the overstory alone, the understory alone, no canopy, one in each quarter | the present input | all differ |
| `turned`: the four kinds in the same quarters, with the numbers of the raster the other way round, so that class 1 becomes class 4 in the table and in the map | `kinds` | the same |
| `halves`: the present class in the west and one without its understory in the east | the present input | all differ |
| `burn`: the present class everywhere, and a burn severity raster on a finer grid, shifted against the case, that is severe in the eastern half; the burn class takes the understory away | `halves` | the same |

So DHSVM reads a table of several classes from this package, with every kind
of canopy; the number of a class in the map finds its lines in the table; and
a class that a burn makes is the class that a map would name.

## What stops DHSVM, and what the package refuses: accepted

One entry of the Camp Branch input was changed by hand, and DHSVM ran for the
first day. The package got the same class through the configuration. It has to
refuse what stops DHSVM and write what does not (`limits.csv`).

| change | the package | DHSVM |
|---|---|---|
| none | writes it | status 0 |
| the overstory has no leaf area in December; the run is of 1 January | refuses it | status 255, "Overstory LAI must be > 0" |
| a leaf area index of 0.01 in December | writes it | status 0 |
| the understory has no leaf area in January | writes it, with a note | status 0, no NaN |
| trunk space 0.05 of 20 m, 1.0 m, over an understory of 1.5 m | refuses it | status 48, "Trunk space height below "center" of lower boundary" |
| trunk space 0.06, 1.2 m | writes it | status 0 |
| a thirteenth monthly albedo | refuses it | status 51, the key is named |
| the class is named `Glacier_north` | writes it, with a note | status 0; the snow of all 4,334 cells is set to 5 m of water |
| blanks at the end of a line, up to 253 characters | writes such a line | status 0 |
| one blank more | refuses to write it | status 51: the key in the last line of the file is not found |

One more run is for T16, which writes the constants. With a `Reference
Height` of 10 m over the trees of 20 m DHSVM ends with status 0, and
evapotranspiration, the wind in the canopy and the mass error are NaN, 390
numbers of `Aggregated.Values` in one day. The flow still looks right: summed
over the reaches it is 0.3% less than without the change.

## The burn classes of the earlier scripts: accepted

The three scripts in `qgis_CA/` made vegetation maps of Camp Branch from a
raster of burn severity (RdNBR): `rdnbr_to_veg_bs.py`,
`make_2class_veg_map.py` and `make_4class_veg_map.py`. With their limits in
the configuration (`burn_maps.csv`):

| map | a class begins at | basin cells | cells that differ |
|---|---|---|---|
| `veg_bs` | 62, 541 | 4,334 | 0 |
| `veg_bs_2c` | 541 | 4,334 | 0 |
| `veg_bs_4c` | 62, 181, 541 | 4,334 | 0 |

Outside the basin the earlier maps have class 0, which stops DHSVM or reads
the memory before the table (PLAN.md, section 4); here those cells keep the
class they had before the fire. The raster and the three maps are the
maintainer's and are not in this repository. The script leaves this part out
without them, and says so.

## Canopy kinds: reported, no limit

Each kind in the whole basin, with the values of the present class for the
layers that it keeps. Each ran twice, from the state of the case and from its
own state a year later, as in `soil_2026_12_27.md`. Flow against the present
class, %, both from their own state; the first five days are dropped, and the
columns are those of that record.

| point | canopy | whole period | November to March | low flow | highest 1% of steps | daily NSE |
|---|---|---|---|---|---|---|
| Chiwawa, outlet | overstory alone | +1.87 | +26.22 | +15.24 | +0.36 | 0.9995 |
| Chiwawa, 259 km2 | overstory alone | +1.68 | +24.16 | +12.51 | +0.13 | 0.9995 |
| Chiwawa, 113 km2 | overstory alone | +1.47 | +22.11 | +7.58 | -0.02 | 0.9995 |
| Chiwawa, 30 km2 | overstory alone | +1.89 | +25.23 | +15.38 | +0.20 | 0.9995 |
| Chiwawa, outlet | understory alone | -2.01 | +11.39 | +20.19 | +0.14 | 0.9918 |
| Chiwawa, 259 km2 | understory alone | -1.56 | +7.90 | +16.15 | +0.59 | 0.9908 |
| Chiwawa, 113 km2 | understory alone | -0.72 | +9.82 | +19.90 | +2.16 | 0.9920 |
| Chiwawa, 30 km2 | understory alone | -1.87 | -1.06 | -0.66 | +0.57 | 0.9914 |
| Chiwawa, outlet | none | -1.00 | +40.06 | +35.29 | +0.26 | 0.9892 |
| Chiwawa, 259 km2 | none | -0.60 | +34.09 | +28.70 | +0.55 | 0.9889 |
| Chiwawa, 113 km2 | none | +0.05 | +32.20 | +26.76 | +1.88 | 0.9907 |
| Chiwawa, 30 km2 | none | -0.71 | +24.29 | +14.47 | +0.81 | 0.9905 |
| Camp Branch, outlet | overstory alone | +2.32 | +2.71 | +4.92 | +1.14 | 0.9989 |
| Camp Branch, outlet | understory alone | +2.00 | +1.26 | +8.90 | -1.50 | 0.9893 |
| Camp Branch, outlet | none | +6.08 | +9.34 | +85.68 | -4.60 | 0.9448 |

Evapotranspiration over the whole run, as DHSVM sums it up in
`Mass.Final.Balance`, mm, from the same runs (`runs.csv`):

| | both layers | overstory alone | understory alone | no canopy |
|---|---|---|---|---|
| Chiwawa, one year | 178 | 152 | 171 | 157 |
| Camp Branch, three years | 2,315 | 2,263 | 2,263 | 2,238 |

- On Chiwawa the year hardly changes, by 2% at most, and the winter does: the
  flow from November to March is up to 40% higher without a canopy. On Camp
  Branch the volume rises by 6% without a canopy and the low flow by 86%.
- The start matters here too. From the state of the case the outlet of
  Chiwawa shows +25.6% from November to March without a canopy, and +40.1%
  from its own state.

All 28 runs ended with status 0; the largest mass error is 0.05 mm.

## What follows

- A case built from the values that a case has now is that case. A difference
  that shows later comes from other values, not from the writing.
- What the package refuses are the classes that stop DHSVM. What DHSVM takes
  in a way that a user would not expect, it writes and names.
- The sixteen default values of a canopy are those of PNNL's Chiwawa example.
  Camp Branch differs in one of them, the moisture threshold of the
  overstory (0.15 for 0.3), so a case like it has to give that value.
- A burn class needs its limits and its values from the user. No number for
  what a burn leaves of a canopy is in this repository.
- T16 writes `Canopy radiation attenuation mode = FIXED`, and judges
  `Reference Height` and `Ground Roughness` with the canopies of the case
  (TASKS.md).

## What this does not show

- Every comparison is between two model runs. No observed flow is used, so
  nothing here says which canopy is nearer to a basin.
- The canopy kinds are not a fire: soil, snow albedo and leaf area after a
  burn were not touched.
- Both cases have `Variable Light Transmittance = TRUE`. With `FALSE` DHSVM
  reads `Radiation Attenuation` in place of three other keys. All four are
  written; that option was not run.
- The network is the same in all runs of a basin, PNNL's on Chiwawa and this
  package's pyflwdir network on Camp Branch, so the two routing engines were
  not compared again.
- The one-day runs are of one basin and one January day.
- Annual NLCD and its class table come with the second pull request.
