# Changes

Changes in each version of Forktail, newest first. A change that alters the files
of a case says so.

## 0.1.0 (not released yet)

First release.

- **One configuration file, one case.** From a basin boundary, Forktail builds the
  terrain, the channel network with channel cut depths, soil classes and depths,
  vegetation classes, and meteorological forcing. The case is model-independent.
  Every variable has its units, source, and license, and `manifest.json` records
  versions, checksums, and the reason for each value.
- **Complete DHSVM input**, including initial states, for
  [pnnl/DHSVM-PNNL](https://github.com/pnnl/DHSVM-PNNL) at `e6f333d`.
- **Complete EF5/CREST input**, without snow or with EF5's Snow-17 model, for
  [chrimerss/EF5](https://github.com/chrimerss/EF5) at `ac5b513`.
- **Automatic downloads for the conterminous United States**: elevation (USGS
  3DEP), soil (USDA-NRCS SOLUS100), land cover (USGS Annual NLCD), and hourly
  meteorological forcing since 1979 (NOAA AORC). Forktail keeps the downloaded
  data, so later builds run offline. You can supply local files instead, for any
  region.
- **NLDAS-2 forcing** (`forcing.form: nldas2`), hourly since 1979 with a grid
  spacing of about 12 km. It requires a free NASA Earthdata account. AORC remains
  the default. Read the README before you use NLDAS-2.
- **Optional scaling to PRISM monthly precipitation**
  (`forcing.monthly_precipitation: prism`) for AORC, NLDAS-2, or your own gridded
  forcing. `docs/precipitation.md` shows where scaling helps and where it does
  not.
- **Station records or your own gridded forcing**, with the time zone checked
  against solar radiation.
- **Two routing engines** for the channel network: pyflwdir, and GRASS GIS where
  it is installed.
- **Burned areas**: new vegetation classes from a burn severity map, with your own
  parameter values.
- **A check report for each case**, one HTML page that shows how the case was
  built, which checks were done and which were not, the source of every value, and
  how to reproduce the case.
- [A quick start](https://github.com/waveletswave/forktail/blob/main/docs/quick_start.md), from installation to a completed DHSVM
  simulation, with figures of the build steps, and
  [a guide to adding a model](https://github.com/waveletswave/forktail/blob/main/docs/adding_a_model.md).

Version 0.1 does not include roads, impervious surfaces in DHSVM, terrain shading,
calibration, a graphical interface, or automatic downloads outside the conterminous
United States. The default soil and vegetation parameters and the EF5 parameters
that Forktail derives are not calibrated. The README explains
[what to know before the first run](https://github.com/waveletswave/forktail/blob/main/README.md#what-to-know-before-the-first-run).

## Before 0.1.0

Forktail grew out of the DHSVM Stream Toolkit (That Works), QGIS and GRASS GIS
scripts that remain in this repository. The tag `toolkit-2026.9.0` preserves them as
they were before work on Forktail began. Until January 1, 2027, the package had the
working name `casewright`.
