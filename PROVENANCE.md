# Where the code comes from

This repository is MIT licensed ([LICENSE](LICENSE)). Some files adapt scripts
from [pnnl/DHSVM-PNNL](https://github.com/pnnl/DHSVM-PNNL), which is under a
BSD 2-clause licence, copyright Battelle Memorial Institute 2020. That licence
was added upstream on 2026-12-19 (`d9a7d10`); its full text, with the notice
and the disclaimer it asks to keep, is in
[LICENSES/DHSVM-PNNL.txt](LICENSES/DHSVM-PNNL.txt) and covers the adapted parts
of the files below.

This list was made on 2026-12-26 by comparing the files with the PNNL
repository and from the notes in their headers. It is not legal advice.

## Adapted from DHSVM-PNNL

Upstream paths are under `CreateStreamNetwork_PythonV/` unless given in full.

| file here | upstream | what is adapted |
|---|---|---|
| `standalone_CA/pipeline/soildepth.py`, `standalone_CA/diagnostics/iso_check_soildepth.py`, `qgis_CA/soildepthscript.py`, `scripts/legacy/*/soildepthscript.py` | `soildepthscript.py` | the depth formula, its weights, caps and powers |
| `scripts/diagnostics/soildepth_sensitivity.py`, `standalone_CA/diagnostics/iso_check2_soildepth.py` | `soildepthscript.py`, through the files above | repeat or vary the same formula |
| `standalone_CA/pipeline/channelclass_standalone.py`, `qgis_CA/channelclass.py`, `scripts/legacy/*/channelclass.py` | `channelclass.py` | slope and area classes, and the table of widths and depths |
| `src/forktail/dhsvm/channel_classes.py` | `channelclass.py`, through `standalone_CA/pipeline/channelclass_standalone.py` | the same |
| `src/forktail/dhsvm/directions.py`, `tests/test_dhsvm_directions.py` | `DHSVM/sourcecode/SlopeAspect.c` | the rule by which a cell's water goes to one of its eight neighbours; rewritten with numpy to follow the directions without running the model, and in the tests once more cell by cell, to compare the two |
| `scripts/acceptance/terrain_shading.py` | `DHSVM/program/make_shade_maps_bin.c`, `DHSVM/program/average_shadow_bin.c`, `DHSVM/sourcecode/InitMetMaps.c` at `e6f333d` | nine places of a few words each, and what is put there instead (`CHANGES`, `CHANGES_IN_THE_MEAN`, `KEPT`), to make maps of the terrain shading with a part of it left out or put right, and a DHSVM that uses the map of the sky. The script compiles PNNL's programs from PNNL's own repository; they are not here. The maps of `own_maps` are made without them |
| `qgis_CA/_archive/rowcolmap.py`, `scripts/legacy/qgis/rowcolmap_legacy_bottom_left.py`, `scripts/legacy/standalone/rowcolmap.py` | `rowcolmap.py` | cell numbering of the stream lines |
| `qgis_CA/_archive/roadaspect.py`, `scripts/legacy/qgis/rowcolmap_robust.py` | `roadaspect.py`, `rowcolmap.py` | the same, with aspect and length |
| `qgis_CA/prep_dhsvm_inputs.py`, `scripts/legacy/*/prep_dhsvm_inputs.py`, `scripts/legacy/createstreamnetwork_legacy_*.py`, `scripts/legacy/standalone_CA_pre_tierE/stream_network.py`, `scripts/legacy/standalone_CA_pre_tierE/vector_attrs.py` | `createstreamnetwork.py`, `streammapfile.py` | the sequence of steps, the attribute names and the stream file layout |
| `qgis_CA/generate_dhsvm_states.py`, `scripts/legacy/*/generate_dhsvm_states.py`, `standalone_CA/pipeline/states.py` | `DHSVM/program/MakeModelStateBin.c`, `DHSVM/program/MakeChannelState.scr` | what the state files hold; rewritten in Python |
| `standalone_CA/run/CA.dhs.template` | `TestCase/*/INPUT*` | the DHSVM input file with its comments; values edited for Camp Branch |
| `src/forktail/soil.py`, `src/forktail/template.yaml` | `TestCase/Chiwawa/INPUT.Chiwawa.Baseline` at `e6f333d` | eight values of its soil class, the defaults for what no texture table gives (`EVERY_CLASS`) |
| `src/forktail/vegetation.py`, `src/forktail/template.yaml` | `TestCase/Chiwawa/INPUT.Chiwawa.Baseline` at `e6f333d` | sixteen values of its vegetation class, twelve for the overstory and four for the understory: the defaults for what says how a canopy passes light, wind and snow and how its stomata close (`EVERY_CLASS`). The forest of the template has the values of `standalone_CA/run/CA.dhs.template`, of which trunk space, albedo and the roots of the overstory are PNNL's |
| `src/forktail/nlcd.py` | `TestCase/Chiwawa/INPUT.Chiwawa.Baseline` at `e6f333d`, lines 286 to 296 | height, leaf area, albedo and least resistance of its understory, for the understory of the four classes of Annual NLCD with trees (`UNDER_A_FOREST`) |
| `src/forktail/template.yaml`, `src/forktail/dhsvm/settings.py` | `TestCase/Chiwawa/INPUT.Chiwawa.Baseline` at `e6f333d` | thirteen of its constants, as the example of the section `models.dhsvm`, and `Snow LAI Multiplier`, which DHSVM asks for and does not use. The reference height of the example is that of `standalone_CA/run/CA.dhs.template`; the depth of the surface snow and the albedo of fresh snow are DHSVM's own values (`InitConstants.c:127`, `600`). All fourteen that it has stand in `CHIWAWA` as well, so that the build and the report can say which numbers of a case are those of another basin. `CHIWAWA_FIXED` has its values of three numbers that this package writes by itself, and `CHIWAWA_MAP` the corners of its grid (`[AREA]`), by which the report tells whether a case lies there |
| `tests/fixtures/dhsvm/keys.csv` | `DHSVM/sourcecode/*.c` at `e6f333d` | the names of the keys that DHSVM looks for in its input file, each with its place in the source; made from it by `scripts/acceptance/t16_input_set.py` |
| `src/forktail/soil_depth.py`, `src/forktail/template.yaml` | `soildepthscript.py` at `e6f333d`, lines 41 to 52 and 67 to 78 | the depth formula and its nine numbers: the weights, maxima and powers of the three terms. The slope, the unit of the area term and the checks are written here; the head of the file says what differs |
| `scripts/acceptance/t23_runs.py` | `DHSVM/program/make_shade_maps_bin.c`, `DHSVM/program/average_shadow_bin.c` at `e6f333d` | five places of a few words each, and what is put there instead (`MENDED`), to make maps of the terrain shading that keep the sunlight. The script compiles PNNL's programs from its own repository; they are not here |

## Values from WRF

[WRF](https://github.com/wrf-model/WRF) is in the public domain. UCAR asks
that its notice stays with full or partial copies; it is in
[LICENSES/WRF.txt](LICENSES/WRF.txt), which is in `license-files` too.

| file here | upstream | what is taken |
|---|---|---|
| `src/forktail/soil.py` | `run/SOILPARM.TBL` at `e209f84` (v4.8.1), section `STAS`, rows 1 to 12 | four of its columns for the twelve USDA texture classes: BB, MAXSMC, SATPSI and SATDK (`COSBY`). Field capacity and wilting point are computed here and are not WRF's REFSMC and WLTSMC |
| `tests/fixtures/wrf/SOILPARM_STAS_1_12.TBL` | the same file, lines 2 to 15 | copied unchanged: the head of section `STAS` and its rows 1 to 12. A test compares `COSBY` with them |
| `src/forktail/nlcd.py` | `run/VEGPARM.TBL` at `e209f84`, section `NLCD40`, eleven of its rows 21 to 40 | six of its columns for classes of Annual NLCD: SHDFAC, RS, ALBEDOMIN, ALBEDOMAX, ZTOPV and ZBOTV (`NOAH`). RS is not used for grassland, pasture, herbaceous wetland and crops |
| `src/forktail/nlcd.py` | `run/MPTABLE.TBL` at `v4.3`, the last version of WRF that has the file, `noahmp_modis_parameters` | the leaf and stem area index of each month for seven of its classes (`LEAVES`). Of the leaves of deciduous forest and of woody wetland only the largest month is used, and of those of mixed forest none (`SEASON`) |
| `tests/fixtures/wrf/VEGPARM_NLCD40.TBL`, `tests/fixtures/wrf/MPTABLE_MODIS_LAI.TBL` | the same two files, lines 126 to 168, and lines 169 to 190 and 282 to 307 | copied unchanged. A test compares `NOAH` and `LEAVES` with them |

## Values from a publication

| file here | source | what is taken |
|---|---|---|
| `src/forktail/nlcd.py` | Jackson et al. (1996), Oecologia 108, 389-411, doi:10.1007/BF00333714, Table 1 | the number that says how fast the roots thin out with depth, for five of its vegetation types (`BETA`) |
| `src/forktail/nlcd.py` | Kelliher et al. (1995), Agricultural and Forest Meteorology 73, 1-16, doi:10.1016/0168-1923(94)02178-M, Table 1 and page 8 | the mean of the largest conductance of a leaf in temperate grassland and in crops, 8 and 12 mm/s, for the least resistance of grassland, pasture, herbaceous wetland and crops (`LEAF`) |
| `src/forktail/nlcd.py` | Brown et al. (2025), Remote Sensing of Environment 326, 114797, doi:10.1016/j.rse.2025.114797, and its data: Brown, L.A. (2025), The GROUNDED EO database, Zenodo, doi:10.5281/zenodo.14293472, CC BY 4.0 | the season of the leaves in deciduous forest, computed here from the plant area and the wood area that they give for plots of the National Ecological Observatory Network at 14 sites (`SEASON`) |
| `src/forktail/sun.py` | U.S. Naval Observatory, Computing Approximate Solar Coordinates, https://aa.usno.navy.mil/faq/sun_approx | the formulas for the place of the sun |
| `src/forktail/aorc.py` | WMO-No. 8 (2018), Guide to Instruments and Methods of Observation, annex 4.B | the formula for the pressure of water vapour at saturation, over liquid water, and that for its pressure from specific humidity |
| `src/forktail/evapotranspiration.py` | ASCE-EWRI (2005), The ASCE Standardized Reference Evapotranspiration Equation, ISBN 0-7844-0805-X, Eqs. 1, 34 to 37, 65 and 67, and Table 1 | the equation for a short crop and hours, with its constants |
| `tests/test_evapotranspiration.py` | the same, appendix C, as the documentation of shyft gives it, https://shyft.readthedocs.io/en/latest/content/hydrology/tutorials/penman-monteith-verification-single-method/penman-monteith-verification-single-method.html | the weather and the evapotranspiration of 29 hours at Greeley, Colorado (`GREELEY`) |
| `src/forktail/template.yaml`, `scripts/acceptance/t20_ef5.py` | Flamig, Vergara and Gourley (2020), Geoscientific Model Development 13, doi:10.5194/gmd-13-4943-2020, Table 5 | Manning's n of the ground in a forest and in grassland, 0.1 and 0.17 |
| `src/forktail/ef5/parameters.py`, `scripts/acceptance/crest_again.py` | Pan et al. (2004), Water Resources Research 40, W06303, doi:10.1029/2004WR003069, section 2.4 | the slope of a cell whose next one is not lower: that down to the first lower cell on the way of the water, over the length of the way. The paper fills the pits first, which is not done here, and that the way ends at the bed of a channel is not from it |
| `src/forktail/ef5/snow.py`, `scripts/acceptance/crest_again.py` | Anderson (2006), Snow Accumulation and Ablation Model - SNOW-17, NOAA National Weather Service, https://www.weather.gov/media/owp/oh/hrl/docs/22snow17.pdf | the melt factor and its course through the year as published, beside that of EF5 |
| `src/forktail/template.yaml`, `scripts/acceptance/t20_snow.py` | NWSRFS User Manual IV.2.2-SNOW-17 (2004), Initial Parameter Values for the HYDRO-17 Snow Model, NOAA National Weather Service, https://www.weather.gov/media/owp/oh/hrl/docs/422snow17.pdf | the ranges of the parameters of Snow-17, from which the example and the acceptance runs have their numbers |

## Written for this repository

| file here | note |
|---|---|
| `standalone_CA/pipeline/segments_from_raster.py`, `network_files.py` | network built from the stream and direction rasters; writes DHSVM's file formats, and takes the class table from `channelclass_standalone.py` |
| `standalone_CA/pipeline/slope_fill.py`, `slope.py`, `hydrology.py`, `clip.py`, `bins.py`, `paths.py`, `compare*.py`, `run_*.sh` | call GRASS as a program where they need it |
| `standalone_CA/diagnostics/drop_analysis.py`, `check_network_orientation.py`, and the remaining diagnostics | a drop analysis with pyflwdir that was meant to follow Broscoe (1959) and Tarboton et al. (1991) and does not (`docs/audit/constant_drop_2026_12_31.md`) |
| `standalone_CA/prep/`, `standalone_CA/run/*.py`, `standalone_CA/tests/` | |
| `qgis_CA/` and `scripts/legacy/`, files not listed above | burn severity, vegetation maps, area block, plots |
| `scripts/diagnostics/` | `cross_engine/compare_engines.py` imports and runs a WW-DHSVM checkout (Zhi Li, UConn) |
| `src/forktail/ef5/`, `scripts/acceptance/crest_again.py` | written from the source of chrimerss/EF5, public domain, which they cite line by line; none of its code is copied |
| `src/forktail/constant_drop.py` | the constant drop test, written from Tarboton, Bras and Rodriguez-Iturbe (1991), Hydrological Processes 5, 81-100, doi:10.1002/hyp.3360050107, and Tarboton and Ames (2001), doi:10.1061/40569(2001)166. TauDEM, GPL-3, was run beside it as a program, and none of its code is here. The rule for the least area that the report suggests is this package's own |
| `src/forktail/ef5/uniform_rain.py` | its control file follows `tests/mass_balance/basin_test.py` of chrimerss/EF5, public domain |
| `src/forktail/`, files not listed above | `segments.py` and `dhsvm/stream_files.py` are moved from `standalone_CA/pipeline/` |

## When adapted code moves into the package

The channel classes (T07) were the first, the soil depth formula (T13) the
second. In the same pull request: name the upstream file in the header of the
new file and add the file to the table above. `LICENSES/DHSVM-PNNL.txt` is in
`license-files` in `pyproject.toml`, so the notice travels with the wheel.

## Data in the repository

`standalone_CA/tests/fixtures/CA_28m/`: Camp Branch rasters derived from the
USGS 3DEP elevation model, and this pipeline's own output. PNNL's Chiwawa case
is not distributed here; scripts fetch it from upstream. Two reports,
`docs/reports/chiwawa.html` and `chiwawa_gauge.html`, have maps, charts and
tables that were made from it. Those of `docs/reports/camp_branch_aorc.html`
were made from USGS 3DEP, SOLUS100, Annual NLCD and AORC; each report names its
data with their terms.
`docs/figures/`: pictures of two cases that `scripts/figures/draw.py` made from
the same four sources. The boundary of the Chiwawa in them is the outline of the
basin mask of PNNL's example, which is under BSD 2-clause
(`LICENSES/DHSVM-PNNL.txt`), and that of Cane Creek is
`docs/examples/cane_creek.geojson`. The bird in them, `black_bird.svg`, is a
little forktail, drawn by hand for Forktail.
`tests/fixtures/taudem/camp_branch.txt`: a table that TauDEM 5.3.8 wrote for
Camp Branch, from the directions and the elevation of this package.
`docs/audit/chiwawa_gauge_2026_12_30/`: small tables and three figures. The
addresses, the dates and the checksums are in `sources.csv` there. A fourth
figure, `daily_flow_c.png`, came later, from the same data.
- The daily flow at the gauge 12456500: USGS, public domain.
- The precipitation and the snow at three SNOTEL stations: USDA NRCS, taken
  from NOAA's GHCN-Daily; public domain.
- Sums of the precipitation of AORC: NOAA, free for any use.
- Means of PRISM in the cells of AORC: PRISM Group, Oregon State University,
  https://prism.oregonstate.edu, accessed 2026-12-30 through NHDPlus Version 2
  and StreamCat of the EPA. PRISM allows to reproduce and to distribute its
  data with this note.
- The days of the runs, and sums of the precipitation of PNNL's tables: from
  AORC and from PNNL's Chiwawa example, which is under BSD 2-clause
  (`LICENSES/DHSVM-PNNL.txt`).

`docs/audit/dem_2026_12_31/`: small tables of counts, differences and flows.
They were made from the elevation maps of USGS 3DEP, which are in the public
domain, with the weather of AORC, SOLUS100 and Annual NLCD, and for the Chiwawa
from PNNL's example, which is under BSD 2-clause (`LICENSES/DHSVM-PNNL.txt`).

`docs/audit/prism_2027_01_01/`: tables of sums, factors and differences, and
`docs/figures/precipitation.png`, which `scripts/figures/precipitation.py` draws
from them. Fetched on 2027-01-01. The basin of the Chiwawa is that of PNNL's
example (BSD 2-clause, `LICENSES/DHSVM-PNNL.txt`), and that of Camp Branch is
`tests/fixtures/camp_branch/`.
- Monthly precipitation: PRISM Group, Oregon State University,
  https://prism.oregonstate.edu, accessed 2027-01-01. PRISM allows to reproduce
  and to distribute its data with this note.
- Sums of the hours of AORC: NOAA, free for any use. Those of NLDAS-2: NASA,
  doi:10.5067/THUF4J1RLSYG, free for any use.
- The precipitation of 79 gauges and the flow at the gauge 12456500: USGS,
  public domain.
- The precipitation of eight more stations: USDA NRCS and the observers of NOAA,
  taken from NOAA's GHCN-Daily; public domain.
- The bird in the figure is `docs/figures/black_bird.svg`, drawn by hand for
  Forktail.
`docs/audit/nldas2_2027_01_01/`: small tables of differences, means, sums and
flows.
- From NLDAS-2, NASA/GSFC/HSL (2021), NLDAS Primary Forcing Data L4 Hourly 0.125 x
  0.125 degree V2.0, edited by David M. Mocko, NASA GES DISC,
  doi:10.5067/THUF4J1RLSYG, accessed 2027-01-01; open for any use, and NASA asks
  to be named.
- From the temperature and the rain of stations in NOAA's GHCN-Daily, which are
  in the public domain, and from AORC, NOAA, free for any use.
- The flows are those of runs with these two weathers, 3DEP, SOLUS100 and Annual
  NLCD.

`tests/fixtures/mrlc/`: two answers of the map server of Annual NLCD, without
any part of the map.
`tests/fixtures/leaf_area/`: small tables made from three published sets of
measured leaf area. The README there says how each was made and has the
checksums.
- `neon_ten_days.csv`, `neon_sites.csv`: from the data of Brown et al. (2025),
  above; CC BY 4.0.
- `harvard_forest.csv`: from Matthes, J., Munger, W., Wofsy, S. (2026), Biomass
  Inventories at Harvard Forest EMS Tower since 1993, HF069 (v.47),
  doi:10.6073/pasta/83d7c9df96f1a151b5375662d81784ad; CC0 1.0.
- `missouri_ozark.csv`: from Wood et al. (2022), Leaf-area index of Oak-Hickory
  Forest at Missouri Ozark (MOFLUX) site: 2007-2022,
  doi:10.25581/ornlsfa.028/1906782; CC BY 4.0.

## Ideas

The checker this package relies on, [wader](https://github.com/waveletswave/wader),
is a separate project by the same author, started on 2026-10-30.

A few acceptance criteria in `docs/plan/TASKS.md` (T14 to T16: root fractions,
LAI range, rain totals within 0.1%, matching time steps) follow a task list
that Aayushman Subedi wrote in November 2026 for checking WW-DHSVM cases. The
wording is our own.
