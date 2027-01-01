# Changes

What is new in each version of Forktail, the newest first. A change that gives
a case other files than the version before says so.

## 0.1.0 (not released yet)

The first release.

- **One configuration file, one case.** From the boundary of a basin Forktail
  builds the terrain, the channel network with its cut depths, the classes and
  the depth of the soil, the classes of the vegetation, and the weather. The
  case belongs to no model. Every variable has its units, its source and its
  license with it, and `manifest.json` has the versions, the checksums and the
  reason for each value.
- **The whole input of DHSVM**, with the state at the start, for
  [pnnl/DHSVM-PNNL](https://github.com/pnnl/DHSVM-PNNL) at `e6f333d`.
- **The whole input of EF5/CREST**, without snow or with EF5's Snow-17, for
  [chrimerss/EF5](https://github.com/chrimerss/EF5) at `ac5b513`.
- **Downloads for the conterminous United States**: elevations of USGS (3DEP),
  soil of USDA-NRCS (SOLUS100), land cover of USGS (Annual NLCD) and hourly
  weather of NOAA since 1979 (AORC). What was fetched is kept, and a later
  build needs no network. Files of your own will do as well, and everywhere.
- **NLDAS-2, a second hourly weather to download** (`forcing.form: nldas2`),
  since 1979 in cells of about 12 km. It needs a free account of NASA
  Earthdata. AORC stays the default. The README says what to look at first.
- **The monthly precipitation of PRISM**, on request
  (`forcing.monthly_precipitation: prism`): the hours of AORC or of a grid of
  your own are scaled to it. `docs/precipitation.md` says where that helps and
  where it does not.
- **Weather of stations or of a grid**, with its clock held against the sun.
- **Two routing engines** for the channel network: pyflwdir, and GRASS GIS
  where it is installed.
- **Burned ground**: new vegetation classes from a map of burn severity, with
  values of your own.
- **A report on each case**, one HTML page: how the case was made, what was
  checked and what was not, where every number comes from, and how to make the
  case again.
- [A quick start](docs/quick_start.md), from an empty computer to a finished
  run of DHSVM, with figures of what a build does, and
  [how to add a model](docs/adding_a_model.md).

It has no roads, no impervious ground, no terrain shading, no calibration, no
graphical interface, and no downloads outside the conterminous United States.
Its values for the classes of soil and vegetation and the parameters it derives
for EF5 are calibrated for no basin. The README says
[what to know before the first run](README.md#what-to-know-before-the-first-run).

## Before 0.1.0

Forktail grew out of the DHSVM Stream Toolkit (That Works), scripts for QGIS
and GRASS GIS that are still in this repository. The tag `toolkit-2026.9.0`
has them as they were before the work on Forktail. Until January 1, 2027 the
package had the working name `casewright`.
