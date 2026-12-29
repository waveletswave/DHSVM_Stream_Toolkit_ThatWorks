# Measured leaf area of forests

Small tables made from three published sets of measurements. They are behind
the season that the table for Annual NLCD gives to deciduous forest, mixed
forest and woody wetland (`SEASON` in `src/casewright/nlcd.py`).
[leaf_area_2026_12_29.md](../../../docs/audit/leaf_area_2026_12_29.md) says
how. All values are m2 of one side of leaves, or of leaves and wood, on a m2
of ground.

| file | sha256 |
|---|---|
| `neon_ten_days.csv` | `f6fffef64c6e47895deddc700e316e67d242b451d51da1a4f61e6e1aa16ecb05` |
| `neon_sites.csv` | `fece16e4f50bbf57b75870716e5673e28e319e6272be3a7636058dd084dddb35` |
| `harvard_forest.csv` | `0f24161dbcff0cfb321b367803f267d15efec2afcf3f56104bdf8694f0fe3834` |
| `missouri_ozark.csv` | `658e2fc39f933dfc1e0372e07f367293508f3a68920b0c6a08cca40451bd0389` |

## `neon_ten_days.csv` and `neon_sites.csv`

From `all_fiducial_reference_measurements.csv` of

> Brown, L.A. (2025): The GROUNDED EO database: Extensive fiducial reference
> measurements of vegetation biophysical variables. Zenodo,
> [doi:10.5281/zenodo.14293472](https://doi.org/10.5281/zenodo.14293472).
> [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

7,424,650 bytes, sha256
`d01bfc4d1573affc910a1214c58dda8ec5f67249630c6a79e940c116cd9447fa`. The paper
is Brown et al. (2025), Remote Sensing of Environment 326, 114797,
[doi:10.1016/j.rse.2025.114797](https://doi.org/10.1016/j.rse.2025.114797).
What is here was changed: rows were selected and means were made of them.

The measurements are photographs that the National Ecological Observatory
Network (NEON) took upwards in its plots, and what Brown et al. computed from
them. Each plot has the class of NLCD that it lies in. Taken are the rows of
`NEON` with a plant area (`PAI_up`, not -999) of these sites:

- `deciduousForest`: the 14 sites in the conterminous United States with at
  least four plots of the class and visits from spring to fall. Left out are
  BONA in Alaska; RMNP and SJER with one plot each; KONZ with two plots on 4
  days; and HARV, JERC, OSBS and TALL, where the class was visited on 3 to 9
  days.
- `mixedForest`, `woodyWetlands`: the sites chosen by the same rule. With four
  plots or more, but left out: of mixed forest JERC, OSBS and TALL, where the
  class was visited on 4 to 7 days; of woody wetland DELA, visited in April
  and May alone, TREE, on 4 days from July to September, OSBS, with no visit
  between the end of May and the end of August, and DSNY, which but for one
  plot on one day in May was visited from September to November alone.

`neon_ten_days.csv` has the mean plant area, leaves and wood together, of
every ten days of the year with a visit in any year from 2014 to 2022.
`first_day` is the first of the ten, counted from 1 on January 1, and `days`
the number of days with a visit. The mean is that of the days, and the value
of a day the mean of the plots visited on it.

`neon_sites.csv` has for each site and class the mean latitude of the plots,
the number of plots and of days, the first and the last year, and `wood`: the
area of stems and branches that Brown et al. give for the site (`WAI_up`).
SERC has none.

The first table was computed twice, with programs that share no code, and the
second one was written by a program from the published file.
`scripts/acceptance/measured_leaf_area.py --published FILE` makes the first
one from that file once more: every number of days is the same, and one of the
451 means is 0.01 off, where a half was rounded the other way.

## `harvard_forest.csv`

From `hf069-01-lai-plot.csv` (342,876 bytes, sha256
`eaa34e454560fc7bbf496079ed37108a4db9ee263666a00b248752628b536661`) of

> Matthes, J., Munger, W., Wofsy, S. (2026): Biomass Inventories at Harvard
> Forest EMS Tower since 1993. Harvard Forest Data Archive: HF069 (v.47).
> Environmental Data Initiative,
> [doi:10.6073/pasta/83d7c9df96f1a151b5375662d81784ad](https://doi.org/10.6073/pasta/83d7c9df96f1a151b5375662d81784ad).
> CC0 1.0.

For every day with a visit from 1998 to 2025: the mean of `lai`, which is of
leaves and wood, over the plots with next to no conifers, and the number `n`
of values in it. There are ten such plots, and on seven days some of them have
more than one value. They are A1, A2, A3, B2, B3, B4, C2, C5, D3 and D4: in
`hf069-09-ems-trees.csv` of the same data set (sha256
`4f5f6c1d936e355815a473086dfc3a07a6e14ff030c6ed44776329d702053058`) hemlock and
pines (`hem`, `rp`, `wp`, `ws`) have less than 1% of the basal area of all
rows of living trees there. The next plot, C3, has 1.2%.

## `missouri_ozark.csv`

`LAI_MOFLUX_2007_2022.csv` (12,525 bytes, md5
`4236adb5fa354c2c797e87bcbf3d9659`) of

> Wood, J.D., Widmer, B.W., Anderson, D., Pallardy, S.G., Gu, L., Hosman, K.P.
> (2022): Leaf-area index of Oak-Hickory Forest at Missouri Ozark (MOFLUX)
> site: 2007-2022. ORNL Terrestrial Ecosystem Science SFA,
> [doi:10.25581/ornlsfa.028/1906782](https://doi.org/10.25581/ornlsfa.028/1906782).
> [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

Without its second line, which has the units, and with other line ends;
nothing else was changed. A row has the leaf area with the wood along five
lines of plots around the tower, and -9999 where one was not measured.
