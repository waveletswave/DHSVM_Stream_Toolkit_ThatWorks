# Forktail 🐦‍⬛

A (mostly) painless way to set up distributed hydrologic models.

Forktail prepares terrain, stream networks, soils, vegetation, and
meteorological forcing from a single watershed configuration.
It currently supports DHSVM and EF5/CREST.

Forktail grew out of the *DHSVM Stream Toolkit (That Works)*. It still works.

## Why Forktail?

Forktails are small birds that live along mountain streams in Asia.
They seem to know exactly where the water goes.

I spent months trying to figure out why the streams in my model
were flowing uphill.

## A preprocessor for people who hate preprocessing

![Workflow in four parts. (a) Input: the basin boundary and one configuration file, which forktail init writes. (b) Data retrieval and preprocessing with forktail build: meteorological forcing, land cover, soil texture and depth, terrain and channel network. (c) Model simulation, run by the user: DHSVM, EF5/CREST or another model. (d) Verification with forktail report.](https://raw.githubusercontent.com/waveletswave/forktail/main/docs/figures/overview.png)

*Workflow for the Chiwawa River basin in Washington.* Part (b) shows, from top to bottom, the precipitation of October and November 2012, the land cover of 2012, the clay content of the soil, and the elevation with the channel network, all from the default downloads. The resolutions are those of the source data. The cells of a case have the size that is set with `grid.resolution`, here 90 m. The [quick start](https://github.com/waveletswave/forktail/blob/main/docs/quick_start.md#what-the-build-did) shows part (b) in detail.

One configuration file goes in, and the whole input of a model comes out. Forktail first builds a case that belongs to no model: terrain, channel network with its cut depths, soil classes and depth, vegetation classes, weather. From that case it writes

- the whole input of DHSVM: the input file, the maps, the stream files, the station files and the state at the start;
- the whole input of EF5/CREST, without snow or with EF5's own snow model: the control file, the terrain, a grid of precipitation, of evapotranspiration and with snow of the temperature for every step, and the parameters.

In the conterminous United States the boundary of the basin is the one file that you need. `build` downloads the rest for the basin, and local files will do as well:

| | from | cells |
| --- | --- | --- |
| elevations | 3DEP, the map of the U.S. Geological Survey | about 10 m |
| soil classes | SOLUS100, the soil map of USDA-NRCS | 100 m |
| vegetation classes | Annual NLCD, the land cover of the U.S. Geological Survey, for the year you name | 30 m |
| weather | AORC, NOAA's hourly weather since 1979; of your own, that of stations or of a grid | about 800 m |
| precipitation of each month, on request | PRISM, of Oregon State University, to which the hours are scaled | about 800 m |

**Start with the [quick start](https://github.com/waveletswave/forktail/blob/main/docs/quick_start.md).** It goes from an empty computer to a finished run of DHSVM, first for a basin whose files are in this repository and then for one of your own. [Adding a model](https://github.com/waveletswave/forktail/blob/main/docs/adding_a_model.md) shows how to write the input of another model from the same case.

Forktail needs Python 3.11 or later. Version 0.1 is not out yet, so install it from a clone of this repository. In short:

```bash
pip install .
forktail init my_basin.yaml       # write a commented example configuration
forktail validate my_basin.yaml   # check it, and the files it names
forktail build my_basin.yaml      # write output/standard_case and output/dhsvm
cd output/dhsvm                   # DHSVM is started in the folder of its input file
/path/to/DHSVM INPUT
cd -
forktail report my_basin.yaml     # write output/report.html, one page on the case
```

Set the coordinate system (`grid.crs`), the clock (`time_zone_meridian`) and the period to those of your basin. The first build downloads about 1 GB of weather for each year of the period. Without the settings of a model `build` writes no input for it, and says so.

The settings of EF5 stand in the example as comments under `models.ef5`. With them `build` writes `output/ef5` as well:

```bash
cd output/ef5
/path/to/ef5 control.txt > ef5.log  # EF5 built from github.com/chrimerss/EF5 at ac5b513
```

Take that version: the one of HyDROSLab loses or makes water on its way through the channels.

### Forktail's partner: wader

Forktail writes the input of a model, and [wader](https://github.com/waveletswave/wader) looks for mistakes in it before the model runs. wader is a program of its own, and neither of the two needs the other: what checks an input should not be what made it. For DHSVM ask it after the build and before the run:

```bash
cd output/dhsvm
wader check dhsvm INPUT --json > ../../wader.json
```

### The check report

`report` writes one page for somebody who has not seen how the case was made: where the basin is and how its channels run, its soil, vegetation and weather, how the runs ended, the flow, where every data set and every number comes from, and what the case does not show. The first page has a table of what was looked at. It keeps apart what is in order, what is not, and what nobody has looked at. The report holds the places of the weather stations, their precipitation and the flow, so look at the terms of your data before you pass it on. The page can be made at any time after `build` and holds its maps and charts in one file, `output/report.html`. For DHSVM it repeats what wader found.

The section `report` of the configuration names the file with the answer of wader, the findings that are accepted and why, and flows to compare with, of another run or of a gauge. It also has a place for how the files that you give were made (`preparation`); the page tells how to make the case again, and that is the one thing that only you know. The reports of three test cases are in [`docs/reports/`](https://github.com/waveletswave/forktail/tree/main/docs/reports/).

## The main steps in figures

The first four figures show the Chiwawa River basin in Washington, and the last one the Cane Creek basin in North Carolina. The [quick start](https://github.com/waveletswave/forktail/blob/main/docs/quick_start.md#what-the-build-did) explains the steps.

![Terrain and channel network of the Chiwawa River basin. (a) DEM and basin boundary. (b) D8 flow direction in 63 cells. (c) Delineated basin with the drainage area of every cell. (d) Channel network.](https://raw.githubusercontent.com/waveletswave/forktail/main/docs/figures/terrain.png)

**Terrain and channel network.** The DEM is resampled to the cell size of the case, flow follows the steepest descent to one of the eight neighbours, and a channel begins where the drainage area reaches the threshold that you set.

![Soil and vegetation of the Chiwawa River basin. (a) Soil texture as clay content. (b) Soil depth. (c) Land cover in six classes. (d) Leaf area index of evergreen forest, woody wetland and shrub in every month.](https://raw.githubusercontent.com/waveletswave/forktail/main/docs/figures/ground.png)

**Soil and vegetation.** Every cell has a soil texture class, a soil depth and a land cover class, and the classes give the model its parameters, such as the leaf area index of each month.

![Meteorological forcing of the Chiwawa River basin. (a) Forcing grid with the precipitation of two months. (b) Hourly forcing at one cell for eight days: air temperature, relative humidity, wind speed, shortwave and longwave radiation, and precipitation.](https://raw.githubusercontent.com/waveletswave/forktail/main/docs/figures/forcing.png)

**Meteorological forcing.** Every AORC cell that serves the basin becomes a weather station of DHSVM, with six variables for each hour.

![Precipitation of the Chiwawa River basin, 2011 to 2024. (a) Annual precipitation of AORC, NLDAS-2 and PRISM, and of AORC and NLDAS-2 scaled to PRISM. (b) The same for the mean of every month. (c) Hourly precipitation of AORC and NLDAS-2 in a storm of November 2021, original and scaled. (d) Ratio of AORC, NLDAS-2 and PRISM to four rain gauges in and around the basin.](https://raw.githubusercontent.com/waveletswave/forktail/main/docs/figures/precipitation.png)

**Precipitation by the monthly totals of PRISM.** On request, the hourly precipitation of AORC, or of a grid of your own such as a file of NLDAS-2, is scaled to the monthly totals of PRISM, which [helps in some regions and years and not in others](https://github.com/waveletswave/forktail/blob/main/docs/precipitation.md#where-it-helps).

![Cells without drainage to a channel in the Cane Creek basin. (a) Their nine locations. (b) Opposing flow directions: two cells that drain to each other. (c) DEM correction: the elevation along the flow path, where one cell lowered by 0.3 m connects them to the channel.](https://raw.githubusercontent.com/waveletswave/forktail/main/docs/figures/undrained.png)

**Cells without drainage to a channel.** In DHSVM water stays on the ground in a cell without a lower neighbour, so the build names such places and stops; lowering a few cells of the DEM connects them to a channel.

## What to know before the first run

- **Warm-up.** A cold start (soil at field capacity, no snow) is a guess, and the flow shows it for a long time: 7 months on Chiwawa and 13 on Camp Branch, until every later month was within 5% of a run that did not start cold. Let the period begin a year or more before the time that you want to look at, or start from the state at the end of an earlier run (`models.dhsvm.start`). Two years are safer: on Chiwawa up to 0.9% of the flow of the next year was still missing after one, and less than 0.1% after two (issue #83).
- **Water that reaches no channel.** DHSVM takes its flow directions from the DEM by itself. A case is built only where they lead every cell to a channel; otherwise the build stops, says from how much of the basin they do not, and names the places. `routing.max_stranded_share` lets a share of the basin pass; the case keeps the count and each place in its `manifest.json`.
- **Downloads are kept.** The first build needs the network. What it fetches stays in the folder `cache` beside the configuration (`case.cache_dir`), and a later build reads it there: it gives the same case, and needs no network. Where the computer that runs DHSVM has none, build the case on one that has. USGS puts new surveys into its elevation map all the time. Write the day that the build names, and not today's, into `dem.as_of`, and another computer takes the same map. Only a file that USGS adds later with an older day can change that.
- **The weather of AORC changed in 2016.** Until 2015 its temperature is fitted to the land at 800 m. From 2016 on it comes from a grid of 2.5 km: in steep land it is then too low in valleys and too high on ridges, and the build says how far the two terrains differ in your basin. Do not take a difference between the years before and after for one of the climate. In a snow basin it moves the melt: on Chiwawa the choice between the two terrains is worth 26% of the highest flows of a year.
- **AORC can have too little precipitation behind a mountain range.** On Chiwawa, just east of the crest of the Cascades, it has 110 mm a year less than the newest mean map of PRISM and 315 mm less than the oldest, in the mean of 1992 to 2013, and with every default the flow is a third below that of the gauge (`docs/audit/chiwawa_gauge_2026_12_30.md`). The build does not see that. Where there is a gauge, begin with it: take its mean flow of many years from the precipitation of the same years. In mm a year that flow is 31,557.6 times the m3/s over the area in km2. What is left has to be what such land evaporates. On Chiwawa it is 212 mm, where models of the USGS have 424 and 485 mm for two basins south of it. Then set the precipitation of your case, also over many years, beside the newest mean of PRISM, that of 1991 to 2020: a single year of AORC has between 735 and 1,751 mm on Chiwawa. Without a gauge that map alone would hardly warn you, for on Chiwawa AORC has 92% of it: ask a station in the basin too. The mean of 1981 to 2010 is no test: until 2015 AORC is made with it, and on Chiwawa the two are 1% apart. Where a station says that AORC is wrong, scale its precipitation to the monthly totals of PRISM (`forcing.monthly_precipitation`), or give the case the weather of stations, each with all six variables, or a grid of your own (`forcing.form`). [Precipitation by the monthly totals of PRISM](https://github.com/waveletswave/forktail/blob/main/docs/precipitation.md) shows what the first does on Chiwawa, and where it helps and where it does not. It brings the totals of PRISM and no proof that they are right, and it is no calibration.
- **Terrain shading is left out.** Slope, aspect and shadows do not change the sunlight: every cell gets that of flat, open ground. For the flow of a whole basin that matters less than for a slope, because the light that one slope lacks falls on another. On Chiwawa, a steep basin of 446 km2, to leave it out changes the flow of a year by at most 1.4% with the default values, in the mean of 6 or 22 years, and takes 4 to 7% off the flow of May (`docs/audit/chiwawa_gauge_2026_12_30.md`). A small basin can face one way as a whole: Camp Branch, 3.4 km2 that face southeast, has 2% more flow in a year without it, and with the light turned as if it faced north 3 to 5% less. In small streams with snow the season moves: more than a quarter of those on Chiwawa that drain 1 to 10 km2 have over 20% more or less flow in May of the water year 1971, but at most 4% in the year (with the values of PNNL's example, `docs/audit/terrain_shading_2026_12_30.md`). DHSVM can read maps for it, but do not make them with PNNL's programs as they are: such maps lose a tenth of the sunlight, and the snow then stays too long (the same record).
- **The package's values for a class are a start, not a result.** They come from tables of other models and from papers, and are calibrated for no basin. The season of the leaves in deciduous forest was measured, at 14 places from 32 to 46 degrees north (`docs/audit/leaf_area_2026_12_29.md`), and mixed forest and woody wetland follow it; it is the same for every latitude and every height, and the largest leaf area is still that of another model's table, not a measured one. In mountains the leaves come and go at other times: give a basin there a leaf area of its own (`vegetation.classes`). On Camp Branch the seasons measured at four places in the Appalachians give between 5% less and 6% more flow than that of the table. What another land cover map does to the flow rests on a few values: with the map of 2017 in place of that of 2015, which has grassland on 30% of Camp Branch where forest was, the flow falls by 0.1%, and with other published values it changes by -5% to +2%. Give grassland and the forests a resistance and a moisture threshold of your own (`vegetation.classes`) before you compare years.
- **The parameters of EF5 are calibrated for no basin.** `derived` ones come from the soil, the slopes and the channels that DHSVM gets. On Camp Branch EF5 has 16% more flow than DHSVM from the same case in the water year 2017, and with the station file and the soil of the present case 17% more in 2016 to 2018. Where it rains or thaws for long they will not do. In EF5 the ground can hold any amount of water, where in DHSVM what no longer fits comes to the surface. On Chiwawa about half of the runoff of a first year is still in it at the end: the flow of the melt comes months late, and day by day it has nothing in common with that of DHSVM. The build says in how many cells of your basin the ground would hold more than it has room for. Calibrate `fc`, `under` and `leaki` there before you use the flow. Where snow lies, set the melt factors before these, or one error makes up for the other. On flat land a cell that falls by a few millimetres lets almost no interflow go, and the build does not say so (PLAN.md, section 7).
- **The snow of EF5.** With `snow: none` all precipitation is rain for it, and the build says what share falls at 1 degC or below. `snow: snow17` is EF5's Snow-17. Its eight parameters are yours to give; the example has published ones for a forest of mostly deciduous trees. Take the melt factors that fit how much of the ground your trees cover: on Chiwawa those of open land leave less than half of the snow at the end of May that those of a dense forest of conifers leave. A parenthesis in the wrong place gives EF5 another season of the melt than the published model has: `mfmin` melts the snow, and `mfmax` does little. The build says so with your numbers. What helped on Chiwawa was to give both the mean that the published factor has over the months of the melt, and `nmf` times 6 h / step: the snow was then within 30 mm of the published model's at the end of every month.
- **A land cover map does not show a fire.** Annual NLCD has no class for burned ground: what it calls grassland after a fire can be bare soil, trees that live on, or sprouts. For a fire use a burn severity map and values of your own (`vegetation.burn`).

The measurements are in `docs/audit/`: `end_to_end_2026_12_28.md`, which compares the runs of whole cases with those of the present ones on three basins, `input_set_2026_12_27.md`, `aorc_2026_12_27.md` for the weather, `ef5_input_set_2026_12_28.md` for EF5 and `ef5_snow_2026_12_29.md` for its snow, `nlcd_2026_12_27.md` for the values of a class and for fires, `chiwawa_gauge_2026_12_30.md`, which sets the flow of Chiwawa beside a measured one, and `prism_2027_01_01.md` for the precipitation by the months of PRISM.

## Repository layout

- `src/forktail/`, `tests/`: Forktail and its tests.
- `docs/quick_start.md`, `docs/adding_a_model.md`: how to use Forktail, and how to put another model into it. `docs/examples/` holds what the quick start needs, and `docs/figures/` the figures of these pages.
- `docs/precipitation.md`: AORC, NLDAS-2 and the monthly totals of PRISM, on Chiwawa and beside rain gauges.
- `docs/reports/`: what `forktail report` writes, for Camp Branch and for Chiwawa.
- `docs/plan/`: the plan and the task list. Read [`AGENTS.md`](https://github.com/waveletswave/forktail/blob/main/AGENTS.md) before changing anything.
- `docs/audit/`: the audit trail. What was measured for Forktail, and for the earlier toolkit the standalone rebuild inventory and the per-stage audits (slope conditioning, soil-depth sensitivity, the Tier B unit fix, the Tier E network orientation fix, the drop-analysis Strahler cache, the cross-engine comparison with WW-DHSVM). Forktail was called `casewright` until January 1, 2027, and the records from before keep that name.
- `scripts/`: `acceptance/` holds the checks of Forktail that need data or programs from outside, `figures/` the programs that draw the figures of the pages for users, `diagnostics/` one-off analysis utilities, and `legacy/` earlier QGIS and standalone versions of the scripts. `README_legacy_v0.md` documents the older layout.
- `standalone_CA/`: the pipeline of the earlier toolkit (CLI / HPC). See below.
- `qgis_CA/`: the original QGIS Python Console scripts and its own `README.md`.
- `example_outputs/`: a sample stream-profile figure and its data.
- `DHSVM_Workflow_merged.tex` and `Workflow_for_Preparing_DHSVM_Input_Files_...pdf`: the written narrative of the full workflow.

## The DHSVM Stream Toolkit (That Works)

The scripts that Forktail grew out of are still here. They generate the spatial inputs, stream networks, and initial model states that the Distributed Hydrology Soil Vegetation Model (DHSVM) requires, starting from a watershed polygon and a DEM: the gridded terrain and soil binaries, the topological stream-routing files, and the initial state files, plus the diagnostic GeoTIFFs for inspection. There are two implementations of the same preprocessing logic:

| Implementation | Location | Use |
| --- | --- | --- |
| **Standalone CLI** | [`standalone_CA/`](https://github.com/waveletswave/forktail/tree/main/standalone_CA/) | Validated. Runs from any terminal, including HPC compute nodes with no GUI. Of the two, take this one. |
| **QGIS Python Console** | [`qgis_CA/`](https://github.com/waveletswave/forktail/tree/main/qgis_CA/) | The original implementation. Interactive desktop work and visual debugging. The reference the standalone was validated against. |

The standalone version uses `rasterio` + `geopandas` + `shapely` + `pyflwdir` and calls GRASS GIS for the slope and hydrology stages, instead of the QGIS Python API, so it runs headless and is scriptable into batch jobs.

Both stay where they are and keep working until Forktail replaces them. Their state before the work on Forktail is the tag `toolkit-2026.9.0`.

### The standalone pipeline (`standalone_CA/`)

One command turns a source DEM and a watershed polygon into a complete DHSVM input set. The stages run in dependency order, each checked before the next, driven by environment variables read in `pipeline/paths.py` so a new basin or machine needs no code edits.

The code under `standalone_CA/` is grouped by role.

**`prep/`** fetches and clips the DEM.

- `fetch_dem.py`: fetch a DEM over the basin from USGS 3DEP (the one networked step)
- `prep_dem.py`: reproject to the pipeline CRS at the target resolution, then clip tight to the polygon

**`pipeline/`** runs the processing stages in dependency order, plus orchestration.

- `clip.py`: CA 28 m byte-match reproducer for the regression test
- `slope.py`, `slope_fill.py`: GRASS r.slope.aspect, then CRS stamp and fill conditioning
- `bins.py`: dem / mask / soil / veg binaries plus uniform soil-depth baselines
- `hydrology.py`: GRASS r.watershed, r.stream.extract, r.to.vect (flow, stream raster, stream direction, stream vector)
- `soildepth.py`: dynamic soil depth from the PNNL weighting
- `segments_from_raster.py`, `channelclass_standalone.py`, `network_files.py`: stream segments walked from the stream raster and its direction raster, then stream.class.dat, stream.network.dat (SAVE on every outlet row), and stream.map.dat
- `states.py`: initial Interception / Snow / Soil / Channel states
- `paths.py`: single source of truth for paths and config, env-overridable
- `run_pipeline.sh`: the one-command orchestrator, fail-fast; the GRASS stages are `run_slope_grass.sh` and `run_hydrology_grass.sh`
- `compare.py`, `compare_bin.py`: raster and binary comparison helpers for validation

**`diagnostics/`** holds the figures and checks.

- `quicklook.py`: six-panel diagnostic figure (DEM with network, soil depth, slope, flow, location)
- `drop_analysis.py`: a drop analysis that does not test the streams of the method, kept for the record only ([why](https://github.com/waveletswave/forktail/blob/main/docs/audit/constant_drop_2026_12_31.md)). The check report of Forktail has the constant drop test
- `check_network_orientation.py`: read-only check that the written network drains downhill to the basin mouth (the Tier E invariants)
- `plot_drop.py`, `iso_check_*.py`, `check_slope_units.py`: the drop-sweep plot and the isolation checks

**`tests/`** holds the tests, none of which need GRASS: the synthetic tests of the network stage (`test_segments_from_raster.py`, `test_network_files.py`) and the CA 28 m regression (`test_ca28m_regression.py`, with its rasters and the audited stream files under `tests/fixtures/CA_28m/`).

**`run/`** generates the DHSVM run configuration.

- `make_dhsvm_config.py`, `area.py`, `CA.dhs.template`: render the DHSVM .dhs config, with a DEM-derived [AREA] block and a declared meridian

**`docs/`** holds the documentation: `validation_log.md`, `NEW_WATERSHED_GUIDE.md`, `DCC_SETUP.md`, `BUILD_DCC.md`, and `stream_threshold.md`.

#### Installing it

`pyproject.toml` carries the Python dependencies (numpy, rasterio, geopandas, shapely, pandas) and the test tooling; the pipeline itself stays a set of scripts under `standalone_CA/pipeline/`, run through `run_pipeline.sh`, not an importable package. GRASS GIS is needed on the machine for the slope and hydrology stages (see `standalone_CA/docs/DCC_SETUP.md`).

```bash
python -m pip install -e ".[dev]"        # dependencies plus pytest and pycodestyle
python -m pip install -e ".[analysis]"   # scipy and matplotlib for the diagnostics and the figures
```

#### Running it

For a new watershed, follow `standalone_CA/docs/NEW_WATERSHED_GUIDE.md`. The short version: fetch the DEM, choose the stream support area, run the pipeline, and eyeball the quick-look.

```bash
# set the basin (see paths.py for the full list of variables)
export DHSVM_EPSG=32617
export DHSVM_WATERSHED=/path/your_watershed.shp
export DHSVM_OUT=/path/outputs_yourbasin_10m
export DHSVM_DEM_SOURCE=/path/src_3dep_10m.tif
export DHSVM_DEM_RES=10

python3 standalone_CA/prep/fetch_dem.py "$DHSVM_DEM_SOURCE" --res 10 --watershed "$DHSVM_WATERSHED"
python3 standalone_CA/prep/prep_dem.py "$DHSVM_DEM_SOURCE"
export DHSVM_STREAM_SOURCE_AREA_M2=47571.5  # m2, where a channel begins: your choice, here that of CA
bash standalone_CA/pipeline/run_pipeline.sh
python3 standalone_CA/diagnostics/quicklook.py --run-dir "$DHSVM_OUT" --boundary "$DHSVM_WATERSHED" --out "$DHSVM_OUT/quicklook.png" --title "yourbasin"
```

To reproduce the development basin's calibrated 28 m grid for the regression test, use `clip.py` as the entry instead of `prep_dem.py`, then run the pipeline.

### Validation

The standalone pipeline was validated against the audited QGIS reference on the CA (Camp Branch) test case, stage by stage and end to end. Grid binaries are byte-identical to the reference; rasters are checked for data equivalence, since GRASS and rasterio write different TIFF containers. End to end, hourly streamflow over 2016 to 2018 is numerically equivalent to the QGIS pipeline (NSE 0.99999510, PBIAS -0.000059 percent), the two input sets differing only in a 1-ULP float difference in soil depth and in the stream network. Portability was confirmed by building a full input set on a second basin, AR (Arrowwood), at 10 m and 30 m from its polygon alone.

The stream network is no longer validated against the QGIS reference: in September 2026 the network stage shared by both implementations was found to write every segment upstream, with a headwater as the outlet, and was rebuilt from the stream raster and its flow-direction raster (Tier E). The corrected network is verified by invariants (every segment drains downhill to a basin mouth, dense stream order, one map record per stream cell) and by DHSVM reruns of the manuscript configurations, in which the network moves three-year streamflow by about 0.005 percent at most and the evaluation metrics by 0.001 to 0.002 over the full period (at most 0.003 in any single year). The full record is in `standalone_CA/docs/validation_log.md` and `docs/audit/tier_e_network_orientation_2026_09_22.md`. The corrected network was then compared with the one WW-DHSVM (an independent engine: pyflwdir D8, its own segment builder) draws on the same grid, DEM and support area: the two agree on the trunk and differ in the headwaters, and DHSVM run on the manuscript inputs with either network gives three-year streamflow within 0.08 percent and metrics within 0.007 NSE (`docs/audit/cross_engine_comparison_2026_09_23.md`, `scripts/diagnostics/cross_engine/`).

### Output directory structure

- `DHSVM_input_binaries/`: flat binary grids (`dem.bin`, `mask.bin`, `soil.bin`, `veg.bin`, `soildepth.bin`, plus uniform soil-depth variants) for the `[TERRAIN]` and `[SOILS]` blocks.
- `DHSVM_input_streams/`: topological routing files (`stream.class.dat`, `stream.network.dat`, `stream.map.dat`).
- `modelstate/`: initial-condition files for the `[STATE]` block. `Interception.State.[Date].bin`, `Snow.State.[Date].bin`, `Soil.State.[Date].bin` (Float32), and `Channel.State.[Date]` (ASCII).
- intermediate GeoTIFFs (`elev_clipped.tif`, `slope_filled.tif`, `flow_acc.tif`, and so on) for inspection and for the quick-look.

### Key features and fixes

- **Direct binary serialization.** Float32 and Int8 flat binaries are written natively from Python, with no ESRI ASCII export and no legacy `myconvert` C utility.
- **Physically consistent initial states.** Endianness is handled and channel widths are parsed to produce physically accurate initial channel water volumes, avoiding numerical shock at spin-up.
- **Physical-area stream threshold.** The channel-initiation threshold is set as a support area A_c rather than a fixed cell count, so drainage density is held fixed as resolution changes.
- **Tight clip by default.** `prep_dem` clips the grid to the basin with a zero-cell margin, matching the calibrated CA grid; `--pad-cells` adds a buffer if wanted.
- **Single source of truth for paths.** Every stage reads `paths.py`, with env-overridable roots, so a case or machine change needs only the `DHSVM_*` variables. Both the Python and the GRASS shell layers are parameterized.
- **One-command orchestration.** `run_pipeline.sh` runs the full pipeline fail-fast and was verified to match a step-by-step run byte for byte.
- **Top-left origin convention.** Row/Col assignment uses the top-left origin `stream.map.dat` requires. The earlier bottom-left version is preserved under `scripts/legacy/` and is deprecated.
- **Raster-native stream network.** Segments are walked from the stream raster along the direction `r.stream.extract` computed, so orientation, confluences and outlets come from the flow field rather than from line geometry; outlets are written with `SAVE` so DHSVM records them. The earlier geometric stage is preserved under `scripts/legacy/standalone_CA_pre_tierE/` and is deprecated.

### The QGIS implementation (`qgis_CA/`)

The original scripts, run from the QGIS Python Console with the Processing plugin and the GRASS provider enabled. This is the implementation the standalone was validated against; see [`qgis_CA/README.md`](https://github.com/waveletswave/forktail/blob/main/qgis_CA/README.md) for its own notes. The QGIS workflow is interactive and useful for visual debugging, but it needs a desktop GUI and cannot run on a headless compute node.

## Tests

```bash
python -m pytest
```

runs two suites. `tests/` has some 3,000 tests of Forktail, which need neither the network nor a model. `standalone_CA/tests/` has 31, which take a few seconds: the network stage on synthetic grids (topology, ranks, two outlets, negative direction codes, a cycle, the end-to-end file formats), the invariant check and the writers of the stream files on synthetic networks, and the CA 28 m regression, which reruns `segments_from_raster.py`, `channelclass_standalone.py` and `network_files.py` on the real GRASS-stage rasters of Camp Branch and requires `segments.csv` and `stream_cells.csv` to agree value by value and `stream.class.dat`, `stream.map.dat` and `stream.network.dat` to be byte-identical to the files the audited DHSVM reruns used (`standalone_CA/tests/fixtures/CA_28m/README.md`), and the old threshold sweep on the same DEM (`test_drop_analysis.py` holds the numbers that the script gives, which are no result of the constant drop test). GitHub Actions runs the same suite on Python 3.11 to 3.14 for every push and pull request (`.github/workflows/tests.yml`). A deliberate change to the network stage means regenerating the expected files and recording why in the validation log.

## Licence and sources

MIT, see [`LICENSE`](https://github.com/waveletswave/forktail/blob/main/LICENSE). The soil depth formula, the channel classes and some other scripts are adapted from [DHSVM-PNNL](https://github.com/pnnl/DHSVM-PNNL), copyright Battelle Memorial Institute, under the licence in [`LICENSES/DHSVM-PNNL.txt`](https://github.com/waveletswave/forktail/blob/main/LICENSES/DHSVM-PNNL.txt). The tables of soil and land cover classes in Forktail hold values from [WRF](https://github.com/wrf-model/WRF), which is in the public domain; its notice is in [`LICENSES/WRF.txt`](https://github.com/waveletswave/forktail/blob/main/LICENSES/WRF.txt). [`PROVENANCE.md`](https://github.com/waveletswave/forktail/blob/main/PROVENANCE.md) lists them file by file.

## How to cite

[`CITATION.cff`](https://github.com/waveletswave/forktail/blob/main/CITATION.cff) has the authors, the title and the version; "Cite this repository", at the right of the repository's page, makes a reference of it. Cite with Forktail the model that you ran and the data of your case. Part 8 of the check report names the data and their terms.

---

**Author:** Yiyun Song (Duke University)

**Reference physics:** Wigmosta et al. (1994), *Water Resour. Res.* 30(6), 1665-1679
