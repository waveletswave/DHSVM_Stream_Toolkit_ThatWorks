# Forktail 🐦‍⬛

A (mostly) painless way to set up distributed hydrologic models.

Forktail prepares terrain, stream networks, soils, vegetation, and
meteorological forcing from a single watershed configuration.
It currently supports DHSVM and EF5/CREST.

Forktail grew out of the [DHSVM Stream Toolkit (That Works)](https://github.com/waveletswave/forktail/blob/main/README.md#the-dhsvm-stream-toolkit-that-works). It still works.

[Quick start](https://github.com/waveletswave/forktail/blob/main/docs/quick_start.md) · [Example reports](https://github.com/waveletswave/forktail/tree/main/docs/reports/) · [Before your first run](https://github.com/waveletswave/forktail/blob/main/README.md#what-to-know-before-the-first-run)

## Why the name Forktail?

Forktails are small birds that live along mountain streams in Asia.
They seem to know exactly where the water goes.

I spent months trying to figure out why the streams in my model
were flowing uphill.

So this is a preprocessor for people who hate preprocessing.

## How Forktail works

![Workflow in four parts. (a) Input: the basin boundary and one configuration file, which forktail init writes. (b) Data retrieval and preprocessing with forktail build: meteorological forcing, land cover, soil texture and depth, terrain and channel network. (c) Model simulation, run by the user: DHSVM, EF5/CREST, or another model. (d) Verification with forktail report.](https://raw.githubusercontent.com/waveletswave/forktail/v0.1.0/docs/figures/overview.png)

*Workflow for the Chiwawa River basin, Washington.* Panel (b) shows, from top to bottom, precipitation for October and November 2012, land cover for 2012, soil clay content, and elevation with the channel network, all from the default data sources. The labels give the native resolution of each dataset; `grid.resolution` sets the model grid spacing, here 90 m. The [quick start](https://github.com/waveletswave/forktail/blob/main/docs/quick_start.md#what-the-build-did) describes each step.

From one configuration file, Forktail first builds a **standard case**, a model-independent description of the basin: terrain, channel network and channel cut depths, soil classes and depths, vegetation classes, and meteorological forcing. It then converts the standard case into the complete input for each model you select:

- **DHSVM**, the Distributed Hydrology Soil Vegetation Model: the `INPUT` file, gridded maps, stream network files, station files, and initial states.
- **EF5/CREST**, the Ensemble Framework For Flash Flood Forecasting with the CREST model: the control file, terrain grids, parameters, and gridded precipitation and reference evapotranspiration for each time step. With EF5's Snow-17 model it also writes air temperature grids.

You run the models yourself. To support another model, [write an adapter](https://github.com/waveletswave/forktail/blob/main/docs/adding_a_model.md) that reads the same standard case.

### Data sources

In the conterminous United States, the basin boundary is the only data file you need to provide. `forktail build` downloads the other datasets for your basin. You can also supply local files.

| Input | Default source | Native resolution |
| --- | --- | --- |
| Elevation | USGS 3D Elevation Program (3DEP) | about 10 m |
| Soil texture | USDA-NRCS SOLUS100 | 100 m |
| Land cover | USGS Annual NLCD, for the year you choose | 30 m |
| Meteorological forcing | NOAA AORC, hourly since 1979 | about 800 m |
| Meteorological forcing (alternative) | NASA/NOAA NLDAS-2, hourly since 1979; requires a free NASA Earthdata account | about 12 km |
| Monthly precipitation (optional) | PRISM, Oregon State University | about 800 m |

AORC is the default. You can also select NLDAS-2 (`forcing.form: nldas2`), or supply station records or your own gridded forcing. Hourly precipitation from AORC, NLDAS-2, or your own grid can be [scaled to PRISM monthly totals](https://github.com/waveletswave/forktail/blob/main/docs/precipitation.md). Scaling is off by default.

**Basin size.** DHSVM keeps one file open for each forcing station, so Forktail writes at most 1,000 stations. With AORC, each grid cell becomes a station, which limits a DHSVM basin to about 500 to 650 km². For a larger basin, use NLDAS-2, your own coarser gridded forcing, or station records.

### Install and run

The [quick start](https://github.com/waveletswave/forktail/blob/main/docs/quick_start.md) goes from installation to a completed DHSVM simulation, first for an example basin in this repository and then for a basin of your own. The short version follows.

Forktail requires Python 3.11 or later and has been tested only on Linux:

```bash
python -m pip install forktail
forktail init my_basin.yaml       # write a commented example configuration
```

Edit `my_basin.yaml` for your basin: the boundary file, coordinate system, grid resolution, channel initiation threshold, regional hydraulic geometry, land cover year, simulation period, and time zone meridian. The quick start [explains each setting](https://github.com/waveletswave/forktail/blob/main/docs/quick_start.md#7-a-basin-of-your-own). Then build the case:

```bash
forktail validate my_basin.yaml   # check the configuration and the files it names
forktail build my_basin.yaml      # write output/standard_case and output/dhsvm
```

The first build downloads about 1 GB of AORC data per simulated year, and up to 4 GB for some basins. NLDAS-2 needs less than 2 MB per grid cell and year. Later builds read the local cache.

**DHSVM** runs from the folder that contains its `INPUT` file:

```bash
cd output/dhsvm
/path/to/DHSVM INPUT
cd -
forktail report my_basin.yaml     # write output/report.html
```

**EF5/CREST** is turned off in the example configuration. Uncomment the settings under `models.ef5` before the build, and `forktail build` also writes `output/ef5`:

```bash
cd output/ef5
/path/to/ef5 control.txt > ef5.log
cd -
```

Use [chrimerss/EF5](https://github.com/chrimerss/EF5) at commit `ac5b513`. In [four mass balance tests](https://github.com/waveletswave/forktail/blob/main/docs/audit/chiwawa_ef5_2026_12_25.md#ef5), the outlet volume was 99.97% to 100% of the rainfall with this version, and 4% to 122% with HyDROSLab/EF5 at `d71621b`.

### Forktail's partner: wader

[wader](https://github.com/waveletswave/wader) checks model input files for errors before you run the model. It is a separate program. Neither tool depends on the other, so the checks stay independent of the code that wrote the files. For DHSVM, run wader after the build and before the simulation:

```bash
cd output/dhsvm
wader check dhsvm INPUT --json > ../../wader.json
cd -
```

### The check report

`forktail report` writes a single HTML file, `output/report.html`, for readers who did not build the case. It covers the basin and channel network, soils, vegetation, forcing, run status, streamflow, data sources, parameter values, and limitations. The first page marks each applicable check as *passed*, *not passed*, or *not done*. You can write the report at any time after the build.

In the `report` section of the configuration, you can add the wader results (`wader`), known findings and the reasons for accepting them (`expected_findings`), and streamflow from a gauge or another simulation for comparison (`flows`). Use `preparation` to describe how you prepared your own input files, because Forktail cannot infer that from the files.

The report contains station locations, precipitation, and streamflow. Check the terms of use of your data before you share it. See [three example reports](https://github.com/waveletswave/forktail/tree/main/docs/reports/) for Camp Branch and the Chiwawa basin.

## Main processing steps

The first four figures show the Chiwawa River basin in Washington. The last one shows the Cane Creek basin in North Carolina. The [quick start](https://github.com/waveletswave/forktail/blob/main/docs/quick_start.md#what-the-build-did) explains the steps in more detail.

![Terrain and channel network of the Chiwawa River basin. (a) DEM and basin boundary. (b) D8 flow directions in 63 cells. (c) Delineated basin and drainage area. (d) Channel network.](https://raw.githubusercontent.com/waveletswave/forktail/v0.1.0/docs/figures/terrain.png)

**Terrain and channel network.** Forktail resamples the DEM to the model grid and computes D8 flow directions on a copy with filled depressions. A channel begins where the drainage area reaches a threshold that you set. Here, a threshold of 0.405 km² gives 538 reaches. The models receive the unfilled DEM.

![Soil and vegetation in the Chiwawa River basin. (a) Soil texture as clay content. (b) Soil depth. (c) Land cover, with the six largest classes named. (d) Monthly leaf area index for evergreen forest, woody wetland, and shrub.](https://raw.githubusercontent.com/waveletswave/forktail/v0.1.0/docs/figures/ground.png)

**Soil and vegetation.** Each grid cell gets a soil texture class, a soil depth, and a land cover class. Soil depth is estimated from slope and elevation within limits that you set, here 2 to 6 m. The soil and land cover classes determine the model parameters, such as monthly leaf area index (LAI).

![Meteorological forcing for the Chiwawa River basin. (a) Forcing grid with two-month total precipitation. (b) Hourly forcing at one grid cell for eight days: air temperature, relative humidity, wind speed, shortwave and longwave radiation, and precipitation.](https://raw.githubusercontent.com/waveletswave/forktail/v0.1.0/docs/figures/forcing.png)

**Meteorological forcing.** Each AORC grid cell over the basin, 867 in this case, becomes a DHSVM forcing station with six hourly variables. EF5 reads gridded precipitation and reference evapotranspiration instead.

![Precipitation in the Chiwawa River basin, 2011 to 2024. (a) Annual precipitation from AORC, NLDAS-2, and PRISM, and from AORC and NLDAS-2 scaled to PRISM. (b) Mean monthly precipitation from the same sources. (c) Hourly precipitation from AORC and NLDAS-2 during a storm in November 2021, original and scaled. (d) Ratio of AORC, NLDAS-2, and PRISM to four rain gauges in and around the basin.](https://raw.githubusercontent.com/waveletswave/forktail/v0.1.0/docs/figures/precipitation.png)

**Precipitation scaled to PRISM (optional).** Forktail can scale hourly precipitation so that its monthly totals match PRISM. Each forcing cell gets one factor per month, and storm timing does not change. Scaling brings precipitation closer to rain gauges [in some regions and periods, but not in others](https://github.com/waveletswave/forktail/blob/main/docs/precipitation.md#where-it-helps).

![Undrained cells in the Cane Creek basin. (a) Their nine locations. (b) Opposing flow directions: two cells that drain to each other. (c) DEM correction: elevation along the flow path, where lowering one channel cell by 0.3 m restores the drainage.](https://raw.githubusercontent.com/waveletswave/forktail/v0.1.0/docs/figures/undrained.png)

**Undrained cells.** DHSVM computes its own flow directions from the unfilled DEM, so surface water can be trapped where no flow path leads to a channel. `forktail build` stops and lists these locations. In Cane Creek, 304 of 21,679 cells (1.4%) were undrained, at nine locations. Lowering 15 cells by at most 0.42 m [restored the drainage](https://github.com/waveletswave/forktail/blob/main/docs/quick_start.md#7-a-basin-of-your-own). Leave natural depressions, such as sinkholes and lakes without an outlet, unchanged.

## What to know before the first run

The numbers in this section come from two test basins: the snow-dominated Chiwawa River basin in Washington (about 450 km²) and Camp Branch, a forested basin in North Carolina (3.4 km²). The [records](https://github.com/waveletswave/forktail/blob/main/README.md#records) list the full results.

### What is not included

Version 0.1 does not include roads, impervious surfaces in DHSVM, stream temperature, or parameter calibration. Automatic downloads cover only the conterminous United States. Elsewhere, supply local files.

### Warm-up period

A cold start assumes soil moisture at field capacity and no snow, and it affects streamflow for months. Monthly streamflow came within 5% of a warm-start simulation, and stayed there, after 7 months at Chiwawa and 13 months at Camp Branch.

Start the simulation at least one year before the period you want to analyze. Two years are safer: at Chiwawa, annual streamflow was still up to 0.9% too low after one year of warm-up, and less than 0.1% after two ([issue #83](https://github.com/waveletswave/forktail/issues/83)). You can also start from the final state of an earlier run (`models.dhsvm.start`).

### Undrained cells

By default, Forktail builds a DHSVM case only if the flow directions that DHSVM derives from the DEM lead from every cell to a channel. Otherwise the build stops and reports the undrained fraction of the basin and the locations. Inspect these locations before you change the DEM. To accept a small undrained fraction, set `routing.max_stranded_share`. For example, the Chiwawa case in the figures above accepts 1.2% undrained cells. The setting changes only this limit; the water stays where it is. The case records the number and locations of undrained cells in `manifest.json`.

### Downloads and reproducibility

The first build needs internet access. Forktail keeps the downloaded data in `cache/` next to the configuration file (`case.cache_dir`), and later builds of the same case run offline. If DHSVM runs on a computer without internet access, build the case elsewhere and copy it.

USGS updates the 3DEP elevation data continually. To reproduce a case on another computer, set `dem.as_of` to the date that the original build reports, not to the current date. The result can then differ only if USGS later adds a survey with an earlier date.

### AORC changed in 2016

Through 2015, AORC air temperature was adjusted to 800 m climatologies. Since 2016 it comes from a 2.5 km grid, so in steep terrain it is too low in valleys and too high on ridges. The build warns you when the AORC terrain differs strongly from the DEM in your basin. In snow-dominated basins, this affects snowmelt timing: at Chiwawa in water year 2017, assigning stations the AORC terrain elevation instead of the DEM elevation raised the highest 1% of flows by 26%, while total streamflow changed by less than 1% ([record](https://github.com/waveletswave/forktail/blob/main/docs/audit/aorc_2026_12_27.md)).

AORC precipitation also shifted in the two mountain test basins, in 2016 and again around 2020 ([quick start, section 9](https://github.com/waveletswave/forktail/blob/main/docs/quick_start.md#9-before-you-use-a-number)). Do not interpret a difference between the periods before and after 2016 as a climate signal.

### AORC precipitation in the lee of mountains

AORC can underestimate precipitation on the leeward side of a mountain range, and the build cannot detect this. At Chiwawa, just east of the Cascade crest, mean annual AORC precipitation for water years 1992 to 2013 is 110 mm lower than the 1991–2020 PRISM normal and 315 mm lower than the 1971–2000 normal. With all default settings, simulated streamflow is one-third lower than observed ([record](https://github.com/waveletswave/forktail/blob/main/docs/audit/chiwawa_gauge_2026_12_30.md)).

**With a stream gauge,** check the long-term water balance first. Convert mean discharge to runoff depth:

`runoff (mm/yr) = 31,557.6 × mean discharge (m³/s) / drainage area (km²)`

Over many years, precipitation minus runoff approximates evapotranspiration, provided that changes in storage, groundwater exchange, and diversions are small. At Chiwawa, for the same 22 years, AORC precipitation is 1,288 mm/yr and runoff is 1,076 mm/yr. The difference, 212 mm/yr, is about half the evapotranspiration that USGS models give for two basins to the south, 424 and 485 mm/yr. This suggests that AORC underestimates precipitation there.

**Without a stream gauge,** compare multiyear mean precipitation with nearby weather stations as well as with the 1991–2020 PRISM normal. The normal alone would hardly reveal the problem at Chiwawa, where AORC reaches 92% of it. A single year is not enough: annual AORC precipitation there ranges from 735 to 1,751 mm. The 1981–2010 normal is not an independent check, because AORC precipitation through 2015 was derived with it.

If observations show a bias, [scale AORC precipitation to PRISM monthly totals](https://github.com/waveletswave/forktail/blob/main/docs/precipitation.md) (`forcing.monthly_precipitation`), or supply station records or your own gridded forcing with all six variables (`forcing.form`). PRISM can be biased too, and scaling does not replace calibration.

### NLDAS-2 forcing

NLDAS-2 has a grid spacing of about 12 km, so a small basin gets forcing from only one or two grid cells. Its air temperature refers to the mean elevation of a grid cell. DHSVM and EF5 adjust it to the model terrain with `temperature_lapse_rate`, and the build reports the elevation difference.

Compare NLDAS-2 precipitation with a gauge before you use it, as described above for AORC. At Chiwawa, mean NLDAS-2 precipitation for water years 1992 to 2013 is 1,059 mm/yr, less than the measured runoff of 1,076 mm/yr. Where there is snow, check snow water equivalent too: in water year 2010, peak basin-mean snow water equivalent in DHSVM was 205 mm with NLDAS-2 and 376 mm with AORC, because NLDAS-2 is 1.6 °C warmer during winter precipitation.

NLDAS-2 is not an independent check on AORC. AORC takes all variables except precipitation from NLDAS-2 through 2015, and radiation in all years.

Do not compare daily streamflow from November 2 to December 31, 2007 when you use NLDAS-2. Its precipitation is four days late in this period throughout the country. The build warns you about it ([record](https://github.com/waveletswave/forktail/blob/main/docs/audit/nldas2_2027_01_01.md)).

### Terrain shading is not included

Forktail does not adjust solar radiation for slope, aspect, or shadows. Every cell receives the radiation of flat, open ground. For a whole basin the effect on streamflow is small, because sunny and shaded slopes largely compensate. It is larger in small basins and headwater streams:

- **Chiwawa outlet.** With the default parameters, omitting terrain shading changes mean annual streamflow by at most 1.4% and lowers May streamflow by 4% to 7% ([record](https://github.com/waveletswave/forktail/blob/main/docs/audit/chiwawa_gauge_2026_12_30.md)).
- **Chiwawa headwaters.** In the PNNL example case for water year 1971, May streamflow changes by more than 20% in over a quarter of the reaches that drain 1 to 10 km². Annual streamflow changes by at most 4% ([record](https://github.com/waveletswave/forktail/blob/main/docs/audit/terrain_shading_2026_12_30.md)).
- **Camp Branch.** Omitting terrain shading raises annual streamflow by 2% in this southeast-facing basin. It would lower annual streamflow by 3% to 5% if the basin faced north.

DHSVM can read shading maps. Do not create them with the unmodified PNNL programs: those maps lose about 10% of the solar radiation, which delays snowmelt ([same record](https://github.com/waveletswave/forktail/blob/main/docs/audit/terrain_shading_2026_12_30.md)).

### Soil and vegetation parameters

The default parameters for each class come from published studies and the lookup tables of other models. They are a starting point and are not calibrated.

**Leaf area index.** The seasonal cycle for deciduous forest is based on measurements at 14 sites between 32° and 46° N ([record](https://github.com/waveletswave/forktail/blob/main/docs/audit/leaf_area_2026_12_29.md)). Mixed forest and woody wetland follow the same cycle. Peak LAI comes from a lookup table. The defaults use the same leaf-out and leaf-fall timing at every latitude and elevation. This fits mountain basins poorly, so provide local values there (`vegetation.classes`). At Camp Branch, the seasonal cycles from four Appalachian sites change annual streamflow by −5.2% to +6.5%.

**Land cover.** The effect of a different land cover map depends on a few parameters. At Camp Branch, 30% of the basin changed from forest in the 2015 map to grassland in the 2017 map, after a fire in 2016. Using the 2017 map instead of the 2015 map lowers streamflow by 0.1% with the default parameters, and changes it by −5% to +2% with other published values. Before you compare years, set the minimum stomatal resistance and the soil moisture threshold for grassland and forest (`vegetation.classes`).

### EF5 parameters and interflow

The EF5 parameters are not calibrated either. The `derived` option estimates them from the soils, slopes, and channels of the same case. At Camp Branch, EF5 simulates 16% more streamflow than DHSVM in water year 2017, and 17% more in 2016 to 2018 with the station record and soils of the original study.

EF5 places no upper limit on interflow storage. In DHSVM, water that exceeds the soil storage capacity returns to the surface. Water from prolonged rain or snowmelt therefore drains too slowly in EF5. At Chiwawa, about half of the first year's runoff was still stored at the end of the year, snowmelt runoff arrived months late, and daily streamflow did not resemble that of DHSVM. The build reports how many cells may exceed their storage capacity. Calibrate `fc`, `under`, and `leaki` for such basins. Where there is snow, calibrate the melt factors first so that one error does not compensate for another.

On nearly flat land, interflow almost stops in cells that drop by only a few millimeters. The build does not report this ([project plan](https://github.com/waveletswave/forktail/blob/main/docs/plan/PLAN.md), section 7).

### Snow in EF5

With `snow: none`, EF5 treats all precipitation as rain. The build reports the fraction that falls at 1 °C or below.

With `snow: snow17`, EF5 runs its Snow-17 model, and you set eight parameters. The example values are published values for a mostly deciduous forest. Choose melt factors for the forest cover of your basin: at Chiwawa, the open-land values leave less than half as much snow at the end of May as the values for dense conifer forest.

A misplaced parenthesis in EF5 changes the seasonal cycle of the melt factor, so `mfmin` controls the melt and `mfmax` has little effect. The build reports the effect for your parameters. At Chiwawa, a workaround brought month-end snow water equivalent within 30 mm of the published Snow-17 model: set `mfmin` and `mfmax` to the published model's mean melt factor for the melt season, and multiply `nmf` by 6 h / time step ([record](https://github.com/waveletswave/forktail/blob/main/docs/audit/ef5_snow_2026_12_29.md)).

### Burned areas

Annual NLCD has no class for burned ground. Land mapped as grassland after a fire can be bare soil, surviving trees, or resprouting vegetation. For a post-fire simulation, supply a burn severity map and your own parameter values (`vegetation.burn`).

### Records

The records in [`docs/audit/`](https://github.com/waveletswave/forktail/tree/main/docs/audit/) document the methods and results behind these numbers.

| Topic | Record |
| --- | --- |
| Complete cases compared with existing DHSVM cases in three basins | [`end_to_end_2026_12_28.md`](https://github.com/waveletswave/forktail/blob/main/docs/audit/end_to_end_2026_12_28.md) |
| DHSVM input files | [`input_set_2026_12_27.md`](https://github.com/waveletswave/forktail/blob/main/docs/audit/input_set_2026_12_27.md) |
| Simulated and observed streamflow at Chiwawa | [`chiwawa_gauge_2026_12_30.md`](https://github.com/waveletswave/forktail/blob/main/docs/audit/chiwawa_gauge_2026_12_30.md) |
| AORC forcing | [`aorc_2026_12_27.md`](https://github.com/waveletswave/forktail/blob/main/docs/audit/aorc_2026_12_27.md) |
| NLDAS-2 forcing | [`nldas2_2027_01_01.md`](https://github.com/waveletswave/forktail/blob/main/docs/audit/nldas2_2027_01_01.md) |
| Precipitation scaled to PRISM | [`prism_2027_01_01.md`](https://github.com/waveletswave/forktail/blob/main/docs/audit/prism_2027_01_01.md) |
| Terrain shading | [`terrain_shading_2026_12_30.md`](https://github.com/waveletswave/forktail/blob/main/docs/audit/terrain_shading_2026_12_30.md) |
| Land cover parameters and burned areas | [`nlcd_2026_12_27.md`](https://github.com/waveletswave/forktail/blob/main/docs/audit/nlcd_2026_12_27.md) |
| Leaf area index | [`leaf_area_2026_12_29.md`](https://github.com/waveletswave/forktail/blob/main/docs/audit/leaf_area_2026_12_29.md) |
| EF5 input files and comparison with DHSVM | [`ef5_input_set_2026_12_28.md`](https://github.com/waveletswave/forktail/blob/main/docs/audit/ef5_input_set_2026_12_28.md) |
| Snow and interflow in EF5 | [`ef5_snow_2026_12_29.md`](https://github.com/waveletswave/forktail/blob/main/docs/audit/ef5_snow_2026_12_29.md) |

## Repository layout

- `src/forktail/`, `tests/`: the Forktail package and its tests.
- `docs/quick_start.md`, `docs/adding_a_model.md`: the tutorial, and a guide to writing an adapter for another model. `docs/examples/` contains the tutorial files and `docs/figures/` the figures.
- `docs/precipitation.md`: AORC, NLDAS-2, and PRISM precipitation compared for the Chiwawa basin and at rain gauges.
- `docs/reports/`: example check reports for Camp Branch and the Chiwawa basin.
- `docs/plan/`: the project plan and task list. Read [`AGENTS.md`](https://github.com/waveletswave/forktail/blob/main/AGENTS.md) before you contribute.
- `docs/audit/`: validation records for Forktail, and for the earlier toolkit the standalone rebuild inventory and the per-stage audits (slope conditioning, soil-depth sensitivity, the Tier B unit fix, the Tier E network orientation fix, the drop-analysis Strahler cache, the cross-engine comparison with WW-DHSVM). Forktail was called `casewright` until January 1, 2027, and earlier records keep that name.
- `scripts/`: `acceptance/` contains the Forktail checks that need external data or programs, `figures/` the figure scripts, `diagnostics/` one-off analysis utilities, and `legacy/` earlier QGIS and standalone versions of the scripts. `README_legacy_v0.md` documents the older layout.
- `standalone_CA/`: the command-line pipeline of the earlier toolkit. See below.
- `qgis_CA/`: the original QGIS Python Console scripts and their own `README.md`.
- `example_outputs/`: a sample stream-profile figure and its data.
- `DHSVM_Workflow_merged.tex` and `Workflow_for_Preparing_DHSVM_Input_Files_...pdf`: a written description of the full workflow.

## The DHSVM Stream Toolkit (That Works)

Until January 2027 this repository was called `DHSVM_Stream_Toolkit_ThatWorks`. The scripts that Forktail grew out of are still here. They generate the spatial inputs, stream networks, and initial model states that the Distributed Hydrology Soil Vegetation Model (DHSVM) requires, starting from a watershed polygon and a DEM: the gridded terrain and soil binaries, the topological stream-routing files, and the initial state files, plus the diagnostic GeoTIFFs for inspection. There are two implementations of the same preprocessing logic:

| Implementation | Location | Use |
| --- | --- | --- |
| **Standalone CLI** | [`standalone_CA/`](https://github.com/waveletswave/forktail/tree/main/standalone_CA/) | Recommended and validated. Runs from any terminal, including HPC compute nodes with no GUI. |
| **QGIS Python Console** | [`qgis_CA/`](https://github.com/waveletswave/forktail/tree/main/qgis_CA/) | The original implementation. Interactive desktop work and visual debugging. The reference the standalone was validated against. |

The standalone version uses `rasterio` + `geopandas` + `shapely` + `pyflwdir` and calls GRASS GIS for the slope and hydrology stages, instead of the QGIS Python API, so it runs headless and is scriptable into batch jobs.

Both implementations stay in place and keep working until Forktail replaces them. The tag `toolkit-2026.9.0` preserves the repository as it was before work on Forktail began.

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
- `drop_analysis.py`: superseded threshold analysis, kept for reference ([why](https://github.com/waveletswave/forktail/blob/main/docs/audit/constant_drop_2026_12_31.md)). Use the constant drop test in Forktail's check report instead
- `check_network_orientation.py`: read-only check that the written network drains downhill to the basin mouth (the Tier E invariants)
- `plot_drop.py`, `iso_check_*.py`, `check_slope_units.py`: the drop-sweep plot and the isolation checks

**`tests/`** holds the tests, none of which need GRASS: the synthetic tests of the network stage (`test_segments_from_raster.py`, `test_network_files.py`) and the CA 28 m regression (`test_ca28m_regression.py`, with its rasters and the audited stream files under `tests/fixtures/CA_28m/`).

**`run/`** generates the DHSVM run configuration.

- `make_dhsvm_config.py`, `area.py`, `CA.dhs.template`: render the DHSVM .dhs config, with a DEM-derived [AREA] block and a declared meridian

**`docs/`** holds the documentation: `validation_log.md`, `NEW_WATERSHED_GUIDE.md`, `DCC_SETUP.md`, `BUILD_DCC.md`, and `stream_threshold.md`.

#### Installing it

`pyproject.toml` carries the Python dependencies (numpy, rasterio, geopandas, shapely, pandas) and the test tooling; the pipeline itself stays a set of scripts under `standalone_CA/pipeline/`, run through `run_pipeline.sh`, not an importable package. GRASS GIS is needed on the machine for the slope and hydrology stages, and the GDAL Python bindings (`osgeo`) for `slope_fill.py`, `bins.py`, `soildepth.py`, and `states.py` (see `standalone_CA/docs/DCC_SETUP.md`).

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
export DHSVM_STREAM_SOURCE_AREA_M2=47571.5  # channel initiation threshold, m2; this is the CA value, choose your own
bash standalone_CA/pipeline/run_pipeline.sh
python3 standalone_CA/diagnostics/quicklook.py --run-dir "$DHSVM_OUT" --boundary "$DHSVM_WATERSHED" --out "$DHSVM_OUT/quicklook.png" --title "yourbasin"
```

With `DHSVM_DEM_SOURCE` set, `run_pipeline.sh` prepares the DEM again before the other stages. To reproduce the development basin's calibrated 28 m grid for the regression test, use `clip.py` as the entry instead of `prep_dem.py`, then run the pipeline.

### Validation

**Against the QGIS version.** The standalone pipeline was validated against the audited QGIS reference on the CA (Camp Branch) test case, stage by stage and end to end. Grid binaries are byte-identical to the reference; rasters are checked for data equivalence, since GRASS and rasterio write different TIFF containers. End to end, hourly streamflow over 2016 to 2018 is numerically equivalent to the QGIS pipeline (NSE 0.99999510, PBIAS -0.000059 percent), the two input sets differing only in a 1-ULP float difference in soil depth and in the stream network. Portability was confirmed by building a full input set on a second basin, AR (Arrowwood), at 10 m and 30 m from its polygon alone.

**Network orientation.** That comparison could not reveal an error that both implementations shared. In September 2026 the network stage was found to write every segment upstream, with a headwater as the outlet, and was rebuilt from the stream raster and its flow-direction raster (Tier E). The corrected network is verified by invariants (every segment drains downhill to a basin mouth, dense stream order, one map record per stream cell) and by DHSVM reruns of the manuscript configurations. There the correction changes three-year channel inflow, the streamflow used in the manuscript, by about 0.005 percent at most and the evaluation metrics by 0.001 to 0.002 over the full period (at most 0.003 in any single year). The full record is in `standalone_CA/docs/validation_log.md` and `docs/audit/tier_e_network_orientation_2026_09_22.md`.

**Against WW-DHSVM.** The corrected network was also compared with the one that WW-DHSVM, an independent engine (pyflwdir D8, its own segment builder), draws on the same grid, DEM, and support area. The two agree on the trunk and differ in the headwaters. DHSVM run on the manuscript inputs with either network gives three-year streamflow within 0.08 percent and metrics within 0.007 NSE (`docs/audit/cross_engine_comparison_2026_09_23.md`, `scripts/diagnostics/cross_engine/`).

### Output directory structure

- `DHSVM_input_binaries/`: flat binary grids (`dem.bin`, `mask.bin`, `soil.bin`, `veg.bin`, `soildepth.bin`, plus uniform soil-depth variants) for the `[TERRAIN]` and `[SOILS]` blocks.
- `DHSVM_input_streams/`: topological routing files (`stream.class.dat`, `stream.network.dat`, `stream.map.dat`).
- `modelstate/`: initial-condition files for the `[STATE]` block. `Interception.State.[Date].bin`, `Snow.State.[Date].bin`, `Soil.State.[Date].bin` (Float32), and `Channel.State.[Date]` (ASCII).
- intermediate GeoTIFFs (`elev_clipped.tif`, `slope_filled.tif`, `flow_acc.tif`, and so on) for inspection and for the quick-look.

### Key features and fixes

- **Direct binary serialization.** Float32 and Int8 flat binaries are written natively from Python, with no ESRI ASCII export and no legacy `myconvert` C utility.
- **Physically consistent initial states.** Endianness is handled and channel widths are parsed to produce physically accurate initial channel water volumes, avoiding numerical shock at spin-up.
- **Physical-area stream threshold.** The channel-initiation threshold is set as a support area A_c rather than a fixed cell count, so the same physical threshold applies at any resolution. Drainage density still rises slightly on a finer grid.
- **Tight clip by default.** `prep_dem` clips the grid to the basin with a zero-cell margin, matching the calibrated CA grid; `--pad-cells` adds a buffer if wanted.
- **Single source of truth for paths.** Every stage reads `paths.py`, with env-overridable roots, so a case or machine change needs only the `DHSVM_*` variables. Both the Python and the GRASS shell layers are parameterized.
- **One-command orchestration.** `run_pipeline.sh` runs the full pipeline fail-fast and was verified to match a step-by-step run byte for byte.
- **Top-left origin convention.** Row/Col assignment uses the top-left origin `stream.map.dat` requires. The earlier bottom-left version is preserved under `scripts/legacy/` and is deprecated.
- **Raster-native stream network.** Segments are walked from the stream raster along the direction `r.stream.extract` computed, so orientation, confluences and outlets come from the flow field rather than from line geometry; outlets are written with `SAVE` so DHSVM records them. The earlier geometric stage is preserved under `scripts/legacy/standalone_CA_pre_tierE/` and is deprecated.

### The QGIS implementation (`qgis_CA/`)

The original scripts, run from the QGIS Python Console with the Processing plugin and the GRASS provider enabled. This is the implementation the standalone was validated against; see [`qgis_CA/README.md`](https://github.com/waveletswave/forktail/blob/main/qgis_CA/README.md) for its own notes. The QGIS workflow is interactive and useful for visual debugging, but it needs a desktop GUI and cannot run on a headless compute node.

## Tests

```bash
python -m pip install -e ".[dev]"
python -m pytest
```

This runs two test suites. Neither needs internet access or a hydrologic model. GitHub Actions runs the same tests on Python 3.11 to 3.14 for every push and pull request.

- `tests/` contains about 3,000 tests for Forktail.
- `standalone_CA/tests/` contains 31 tests for the earlier toolkit and takes a few seconds. Tests on synthetic grids cover network topology, segment ranks, multiple outlets, negative direction codes, cycles, and file formats. The CA 28 m regression reruns `segments_from_raster.py`, `channelclass_standalone.py`, and `network_files.py` on the Camp Branch GRASS rasters. The segment and cell tables must match value by value, and the three `stream.*.dat` files must be byte-identical to those from the audited DHSVM reruns ([details](https://github.com/waveletswave/forktail/blob/main/standalone_CA/tests/fixtures/CA_28m/README.md)). `test_drop_analysis.py` only preserves the output of the superseded threshold analysis.

After a deliberate change to the network stage, regenerate the expected files and record the reason in the validation log.

## License and sources

Forktail is released under the MIT License, see [`LICENSE`](https://github.com/waveletswave/forktail/blob/main/LICENSE). The soil depth formula, the channel classes, and some other scripts are adapted from [DHSVM-PNNL](https://github.com/pnnl/DHSVM-PNNL), copyright Battelle Memorial Institute, under the license in [`LICENSES/DHSVM-PNNL.txt`](https://github.com/waveletswave/forktail/blob/main/LICENSES/DHSVM-PNNL.txt). The soil and land cover parameter tables contain values from [WRF](https://github.com/wrf-model/WRF), which is in the public domain. Its notice is in [`LICENSES/WRF.txt`](https://github.com/waveletswave/forktail/blob/main/LICENSES/WRF.txt). [`PROVENANCE.md`](https://github.com/waveletswave/forktail/blob/main/PROVENANCE.md) lists the source of each adapted file.

## How to cite

Please cite Forktail, the model you ran, and the datasets you used. [`CITATION.cff`](https://github.com/waveletswave/forktail/blob/main/CITATION.cff) gives the authors, title, and version, and **Cite this repository** on the GitHub page turns them into a reference. Zenodo archives each release with its own DOI, given on the [release page](https://github.com/waveletswave/forktail/releases). Part 8 of the check report lists the datasets and their terms of use.

---

**Author:** Yiyun Song (Earth and Climate Sciences, Duke University)

**DHSVM reference:** Wigmosta et al. (1994), *Water Resour. Res.* 30(6), 1665-1679
