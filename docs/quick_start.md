# Quick start

From an empty computer to a finished run of DHSVM: first on a small basin
whose files are in this repository, then on a basin of your own.

`casewright` prepares the input of hydrological models. You give it the
boundary of a basin, a DEM and one configuration file. For the conterminous
United States it downloads the soil, the land cover and the weather. It writes
every file that DHSVM reads, and from the same case the input of EF5/CREST.
The models are programs of their own, and so is
[wader](https://github.com/waveletswave/wader), which looks for mistakes in
that input before a model runs.

1. [Install casewright](#1-install-casewright)
2. [Build DHSVM and install wader](#2-build-dhsvm-and-install-wader)
3. [A first case](#3-a-first-case)
4. [Look at the flow](#4-look-at-the-flow)
5. [Start from a state](#5-start-from-a-state)
6. [The same case for EF5](#6-the-same-case-for-ef5)
7. [A basin of your own](#7-a-basin-of-your-own)
8. [When a build stops](#8-when-a-build-stops)
9. [Before you use a number](#9-before-you-use-a-number)
10. [Without the rights of an administrator](#10-without-the-rights-of-an-administrator)

**What you need.** A computer with Linux, 2 GB of free disk and a connection
that can take 1.5 GB for sections 1 to 5. On four cores and with a fast
connection these took four minutes. The computer has to reach `github.com`,
`pypi.org` and `files.pythonhosted.org` to install. For a build it has to
reach `storage.googleapis.com` (soil), `www.mrlc.gov` (land cover) and
`noaa-nws-aorc-v1-1-1km.s3.amazonaws.com` (weather), and in section 7
`prd-tnm.s3.amazonaws.com` (DEM). Everything on this page was typed as it
stands here into a new Ubuntu 24.04 and a new Ubuntu 26.04 on 2026-12-30
(`docs/audit/quick_start_2026_12_30.md`). macOS and Windows were not tried.

**How to read it.** Type the boxes with commands from the top to the bottom,
in one window and beginning in an empty folder. A box with `-` and `+` is a
change in a file: the lines with `-` go, those with `+` come, and the others
show the place. The other boxes show what comes out, with `...` for what is
left out.

## 1. Install casewright

```bash
sudo apt-get update
sudo apt-get install -y git python3-venv build-essential cmake
python3 -m venv casewright-env
. casewright-env/bin/activate
git clone https://github.com/waveletswave/DHSVM_Stream_Toolkit_ThatWorks.git
pip install ./DHSVM_Stream_Toolkit_ThatWorks
casewright --version
```
```text
...
casewright 0.1.0.dev0
```

It needs Python 3.11 or later. The first two lines are for Ubuntu and Debian
and need the rights of an administrator; section 10 has a way without them.

The environment holds for this window. In a new one, or after a break, go to
the same folder and activate it again with `. casewright-env/bin/activate`.

## 2. Build DHSVM and install wader

```bash
git clone https://github.com/waveletswave/wader.git
git -C wader checkout --quiet ca3fdf28bcb24563fc78a398cc942f0b22977510
pip install ./wader
export CMAKE_POLICY_VERSION_MINIMUM=3.5 CFLAGS="-std=gnu17 -fpermissive"
bash wader/scripts/build_dhsvm.sh
```
```text
...
/home/you/.cache/wader/dhsvm/e6f333d/bin/DHSVM
```

The second line takes wader as it was when this page was written; a newer one
may have more rules. Its script fetches DHSVM from PNNL's repository at the
commit `e6f333d`, for which `casewright` writes, and builds it. The last line
that it prints says where the program is. The line with `export` is for
computers with CMake 4 or with GCC 14 and later, which refuse DHSVM as it is
written. Older ones do not mind it: with GCC 13 the program is the same, byte
by byte.

## 3. A first case

Camp Branch is a basin of 3.4 km2 in the mountains of North Carolina, under
forest. Its boundary and its DEM are among the tests of this repository.

```bash
mkdir first
cd first
mkdir data
cp ../DHSVM_Stream_Toolkit_ThatWorks/tests/fixtures/camp_branch/basin.geojson data/
cp ../DHSVM_Stream_Toolkit_ThatWorks/tests/fixtures/camp_branch/dem.tif data/
casewright init camp_branch.yaml
```

`init` writes an example configuration in which every setting is explained.
It was made for this basin and the water year 2015. Open `camp_branch.yaml`
in an editor and change the name of the case and of the boundary:

```diff camp_branch.yaml
-  name: my_basin            # letters, digits, "-" and "_"; used in file names
+  name: camp_branch
```
```diff camp_branch.yaml
-  polygon: data/basin.gpkg  # basin boundary, any vector format GDAL reads
+  polygon: data/basin.geojson
```

Then add these lines at its end. They are for the report on the case: where
the answer of wader is, and how the two files were made, which nobody but you
can know.

```yaml camp_branch.yaml
report:
  wader: wader.json
  preparation: >-
    basin.geojson and dem.tif are those of tests/fixtures/camp_branch in the
    repository of casewright, whose README says how they were made
```

`validate` reads the configuration and looks for the files that it names. It
says all that is wrong at once, with the name of the setting.

```bash
casewright validate camp_branch.yaml
```
```text
camp_branch.yaml: ok
  case       camp_branch
  models     dhsvm
  dhsvm      cold start; clock UTC-5
  basin      /home/you/first/data/basin.geojson
  dem        /home/you/first/data/dem.tif
  grid       EPSG:32617, cell size 30 m
  soil       solus100, kept in /home/you/first/cache; layers 0.1, 0.3, 0.6 m
  soil depth formula, 2 to 6 m
  vegetation nlcd, the land cover of 2014, kept in /home/you/first/cache
  forcing    aorc, kept in /home/you/first/cache
  period     2014-10-01 00:00 to 2015-10-01 00:00 UTC, 8760 steps
  output     /home/you/first/output
```

`build` makes the case. The first time it downloads 1 GB, nearly all of it
weather, and keeps the 23 MB that it needs in the folder `cache`. A later
build takes them from there.

```bash
casewright build camp_branch.yaml
```
```text
...
basin: 3766 cells, 3.39 km2; the polygon has 3.44 km2, overlap 96.3%
network: 35 reaches, 266 channel cells
outlet of reach 35: row 82 column 83, x 268515.0 y 3894525.0, 830.97 m, 3.389 km2
...
dhsvm: its own flow directions lead from every basin cell to a channel cell
soil: 1 class from SOLUS100, fetched on ...; of the basin sandy_loam 100.0%; layers 0.1, 0.3, 0.6 m
...
vegetation: 3 classes from Annual NLCD, the land cover of 2014, fetched on ...; of the basin deciduous_forest 68.1%, mixed_forest 31.9%, pasture less than 0.1%
...
forcing: 10 cells of AORC v1.1 serve the basin; 8760 intervals of 60 minutes, stamped with the end of the interval on a clock of UTC
...
  precipitation: 1,644 to 1,779 mm in all, 1,646 to 1,781 mm a year
...
wrote /home/you/first/output/standard_case
wrote /home/you/first/output/dhsvm
start DHSVM in that folder: DHSVM INPUT
```

Read the lines that begin with `note`. They name what the package had to
assume, and `output/build.txt` keeps them. `output/standard_case` is the case
without any model in it, and `output/dhsvm` is all that DHSVM reads.

Now ask wader, before the run:

```bash
cd output/dhsvm
wader check dhsvm INPUT
wader check dhsvm INPUT --json > ../../wader.json
```
```text
...
Result: 0 error(s), 0 warning(s) from 40 rule(s): 40 pass, 0 fail, 0 skipped, 0 not evaluated
```

DHSVM starts in the folder of its input file. A year of this basin takes half
a minute. What it says on the way goes into `dhsvm.log`. At the end it puts
the water balance of the whole run on the screen, in mm on the basin:

```bash
~/.cache/wader/dhsvm/e6f333d/bin/DHSVM INPUT > dhsvm.log
grep "END OF MODEL RUN" dhsvm.log
```
```text
...
  Total Inflow ...................        1693.019
...
  Total Outflow ..................        1663.444
...
  Storage Change .................        29.547
...
  Mass Error (mm).................        -0.027
END OF MODEL RUN
```

What came in is what went out and what stays in the soil, but for the last
number. It should be small beside the others.

## 4. Look at the flow

```bash
cd ../..
casewright report camp_branch.yaml
```
```text
not done: The flow beside another run or a gauge: the configuration names none to compare with, report.flows
Nothing that was looked at is out of order: 19 checks passed. 1 check was not done.
wrote /home/you/first/output/report.html
...
```

Open `output/report.html` in a browser. It is one file and can be copied to
another computer. It begins with a table of what was looked at, then shows
the basin and its channels, the soil, the vegetation, the weather and the
flow, and ends with where every number comes from. Reports of other cases are
in [`docs/reports/`](./reports/).

The flow itself is in `output/dhsvm/output/Streamflow.Only`: for every hour
the water that left the outlet, in m3. The time in front is that at which the
hour begins, on the clock of DHSVM, which is Eastern Standard Time all year
here.

## 5. Start from a state

The first run began with a guess: the soil at field capacity and no snow. The
flow shows such a guess for months. DHSVM leaves its state at the end of a run
in its output folder, and a second case can start there. Copy the
configuration and change three places in the copy:

```bash
cp camp_branch.yaml second.yaml
```
```diff second.yaml
-  output_dir: output        # every generated file goes here
+  output_dir: second
```
```diff second.yaml
-    start: cold
+    start:
+      folder: output/dhsvm/output
+      stamp: 09.30.2015.19.00.00
     # Optional, with the defaults for the first two:
```
```diff second.yaml
-  wader: wader.json
+  wader: wader_second.json
```

Every case has a folder of its own, because a build never writes over an
older one. This one needs no download.

```bash
casewright build second.yaml
cd second/dhsvm
wader check dhsvm INPUT --json > ../../wader_second.json
~/.cache/wader/dhsvm/e6f333d/bin/DHSVM INPUT > dhsvm.log
cd ../..
casewright report second.yaml
```

This is the same year again, from the state that it left the first time. A
small program in `docs/examples` prints the runoff of both runs in mm for each
month. The first number is what drains through the outlet, in km2, from what
the build says.

```bash
python ../DHSVM_Stream_Toolkit_ThatWorks/docs/examples/monthly_runoff.py 3.389 output second
```
```text
         output  second
2014-09     0.0     0.0
2014-10     8.1    21.5
2014-11    48.5    59.4
2014-12    75.4    78.2
2015-01   166.1   166.8
2015-02   107.1   107.2
2015-03   116.8   116.8
2015-04   135.5   135.5
2015-05   106.1   106.1
2015-06    46.7    46.7
2015-07    27.4    27.4
2015-08    15.2    15.2
2015-09     9.2     9.2
sum       862.0   890.0
```

In October the cold start gave less than half of the flow, and from January on
the two runs agree. Here three months were enough; with other weather it was
13 on this basin, and 7 on the Chiwawa. So let the first run begin a year or
more before the time that you want to look at. Two years are safer: on the
Chiwawa up to 0.9% of the flow of the next year was still missing after one,
and less than 0.1% after two.

## 6. The same case for EF5

Leave this section out if you work with DHSVM alone. EF5 needs a few more
libraries, and wader has a script for it too. The line with `export` is for
GCC 16, which stops at a warning.

```bash
sudo apt-get install -y autoconf automake libtiff-dev libgeotiff-dev zlib1g-dev
export CXXFLAGS="-g -O2 -Wno-error"
bash ../wader/scripts/build_ef5.sh
cp second.yaml both.yaml
```
```text
...
/home/you/.cache/wader/ef5/ac5b513/bin/ef5
```
```diff both.yaml
-  output_dir: second
+  output_dir: both
```
```diff both.yaml
-  wader: wader_second.json
+  wader: wader_both.json
```
```diff both.yaml
 models:
+  ef5:
+    snow: none              # all precipitation is rain
+    parameters:             # what they mean is in the comments of the file
+      wm: derived
+      b: derived
+      im: 0
+      ke: 1
+      fc: derived
+      iwu: 50
+      under: derived
+      leaki: derived
+      alpha: derived
+      beta: derived
+      alpha0: derived
+    overland_manning_n: 0.1
+    start: cold
   dhsvm:
```

A `derived` parameter is made from the soil, the slopes and the channels that
DHSVM gets as well. None is calibrated.

```bash
casewright build both.yaml
cd both/ef5
wader check ef5 control.txt
~/.cache/wader/ef5/ac5b513/bin/ef5 control.txt > ef5.log
cd ../dhsvm
wader check dhsvm INPUT --json > ../../wader_both.json
~/.cache/wader/dhsvm/e6f333d/bin/DHSVM INPUT > dhsvm.log
cd ../..
casewright report both.yaml
```
```text
...
Result: 0 error(s), 0 warning(s) from 3 rule(s): 3 pass, 0 fail, 0 skipped, 0 not evaluated
...
Nothing that was looked at is out of order: 26 checks passed. 1 check was not done.
...
```

EF5 puts four warnings about the compression of its own output on the screen,
which do no harm. `both/report.html` has the flow of the two models on one
chart. EF5 gives 1,010 mm in the year where DHSVM gives 890, and that says no
more than that neither is calibrated. The numbers of EF5 are in
`both/ef5/output/discharge.csv`, in m3/s, with the time at which a step ends,
in UTC.

## 7. A basin of your own

You need two files, the boundary and a DEM, and nine settings. The example
here is Cane Creek near Orange Grove in North Carolina, 19.5 km2 of farm land
and forest. It was chosen without knowing what would come, and the build stops
twice. [`docs/examples`](./examples/) has its boundary.

**The boundary** can be in any vector format that GDAL reads and in any
coordinate system. It only picks the outlet. The basin is then every cell of
the DEM that drains there, and the build stops where the two overlap by less
than 90%. In the United States
[StreamStats](https://www.usgs.gov/streamstats/identify-study-area-and-delineate-basin)
draws a boundary for a point on a stream and gives it as GeoJSON or shapefile.
For a gauge of the U.S. Geological Survey the
[NLDI](https://api.water.usgs.gov/docs/nldi/basin) has one, at
`https://api.water.usgs.gov/nldi/linked-data/nwissite/USGS-02096846/basin?f=json&splitCatchment=true`
with the number of your gauge in it. (What these two give is reported from
their own pages. They were not tried for this page.)

```bash
cd ..
mkdir own
cd own
mkdir data
cp ../DHSVM_Stream_Toolkit_ThatWorks/docs/examples/cane_creek.geojson data/basin.geojson
python -c "import geopandas; print(geopandas.read_file('data/basin.geojson').to_crs(4326).total_bounds)"
```
```text
[-79.20799  35.9804  -79.16016  36.03709]
```

**The DEM** has to reach beyond the basin on every side, by 1 km or more, so
that it covers the cells of the weather whole. The four numbers above are
west, south, east and north in degrees; 0.02 degrees more on every side are
enough. The DEMs of the U.S. Geological Survey (3DEP) come in tiles of one
degree, named by their north-west corner. This basin lies on both sides of 36
degrees north and needs two, `n36w080` and `n37w080`. `rio`, which came with
`casewright`, takes out of them what is needed:

```bash
TILES=https://prd-tnm.s3.amazonaws.com/StagedProducts/Elevation/1/TIFF/current
rio merge --bounds "-79.23 35.96 -79.14 36.06" $TILES/n36w080/USGS_1_n36w080.tif $TILES/n37w080/USGS_1_n37w080.tif data/dem.tif
casewright init cane_creek.yaml
```

These are the tiles of 1 arc-second, about 30 m. For a grid of 10 m take those
of 1/3 arc-second, with `13` in place of `1` in both places of the address.
The build brings the DEM to your grid.

**The settings:**

| setting | what to give |
|---|---|
| `case.name` | a name for the case |
| `basin.polygon`, `dem.path` | your two files. Say in `dem.source` where the DEM is from; the case and the report keep it |
| `grid.crs` | a system in metres that is true to area at the basin, such as its UTM zone. The zone is (longitude + 180) / 6, rounded up, and in the north its number is EPSG:32600 plus the zone. Here (-79.2 + 180) / 6 = 16.8 gives zone 17, `EPSG:32617` |
| `grid.resolution` | the size of a cell in m. DHSVM took half a minute for a year of Camp Branch, 3,766 cells of 30 m, and three minutes for one of Cane Creek, 21,677 cells |
| `routing.channel_area_m2` | a channel begins where this area drains, so it says how many channels there are. The example has 0.05 km2, for a steep and wet basin. Compare the map in the report with the streams of a topographic map. [`stream_threshold.md`](../standalone_CA/docs/stream_threshold.md) tells how to find the number from the DEM |
| `channels.hydraulic_geometry` | the region that the width and the depth of the channels are taken from; the file lists the eight |
| `vegetation.year` | the year of the land cover map, from 1985 on; before a fire or a clearing, if the case is for the time before it |
| `period` | the start and the end, in UTC. Begin at midnight of the clock below, which is 05:00 UTC for -75. The weather, AORC, begins in February 1979. Each year is about 1 GB to download |
| `models.dhsvm.time_zone_meridian` | the clock of DHSVM: -75 for Eastern, -90 for Central, -105 for Mountain and -120 for Pacific Standard Time |

Everything else has a value that lets a case run, and nothing of it is
calibrated for your basin (section 9). Outside the conterminous United States
the three downloads have no data. There, give maps and weather of your own:
the comments under `soil`, `vegetation` and `forcing` show how.

For Cane Creek the changes are these. One month is enough to see whether the
build goes through; take years later.

```diff cane_creek.yaml
-  name: my_basin            # letters, digits, "-" and "_"; used in file names
+  name: cane_creek
```
```diff cane_creek.yaml
-  polygon: data/basin.gpkg  # basin boundary, any vector format GDAL reads
+  polygon: data/basin.geojson
```
```diff cane_creek.yaml
-  channel_area_m2: 50000    # a channel starts where this area drains
+  channel_area_m2: 100000
```
```diff cane_creek.yaml
-  hydraulic_geometry: conterminous_us
+  hydraulic_geometry: appalachian_highlands
```
```diff cane_creek.yaml
-  year: 2014                # it has no default: a forest that burned or was
+  year: 2019                # it has no default: a forest that burned or was
```
```diff cane_creek.yaml
-  start: 2014-10-01T00:00
-  end: 2015-10-01T00:00     # the end of the last time step
+  start: 2019-10-01T05:00
+  end: 2019-11-01T05:00
```
```bash
casewright build cane_creek.yaml
```
```text
casewright: DHSVM would leave water on the ground:
  - from 515 of the 21675 basin cells (2.38%) DHSVM's own flow directions, which it takes from the DEM, lead to no channel cell; their water would stay on the ground, in 11 places, of which the 10 with the most cells follow
  - x 663645.0 y 3984825.0: 159 cells; the water goes round in 2 of them
...
repair the DEM at these places, so that the water finds a way down to a channel, or raise routing.max_stranded_share from 0 to 0.0238 or more to go on anyway
```

**The DEM needs a repair.** DHSVM lets water run to the lowest neighbour of a
cell. Where no neighbour is lower, the water stays, and DHSVM says nothing.
Most DEMs have such places: level ground, a pond, a valley behind the
embankment of a road, a valley narrower than a cell. To fill them is not
enough, because that leaves level ground. `lower_dem.py` in `docs/examples`
opens a way out of them. It follows the water of every cell down to the outlet
and lowers those cells on the way that are not below the one before.

```bash
python ../DHSVM_Stream_Toolkit_ThatWorks/docs/examples/lower_dem.py cane_creek.yaml data/dem_lowered.tif
```
```text
lowered 172 cells, 8 of them by more than 1 m. Look at the deepest places on a map:
  2.08 m at x 662835.0 y 3985365.0
...
```

Look at those places before you go on. Here they are valleys narrower than a
cell: a DEM with cells of 10 m has ground as low as that in 156 of the 172
cells, and less than half a metre higher in 15 more. An embankment can be 10 m
high, and to cut through it is right as well, because the water passes below
the road. Where water does stay, in a sinkhole or a lake without an outlet,
leave the DEM alone and allow the share of the basin with
`routing.max_stranded_share`. The package itself changes no DEM. This is your
decision, so write it down where the DEM is named:

```diff cane_creek.yaml
-  path: data/dem.tif        # should reach beyond the basin on every side
+  path: data/dem_lowered.tif
```
```diff cane_creek.yaml
-  source: USGS 3DEP
+  source: USGS 3DEP, 1 arc-second, lowered with docs/examples/lower_dem.py of casewright
```
```bash
casewright build cane_creek.yaml
```
```text
casewright: SOLUS100: 79 cells of the basin, 0.4% of it, have no value. Set soil.missing_in_basin to nearest to give them the class of the nearest cell that has one
```

**The soil map has holes**, mostly at open water and bare rock. For a few
cells the nearest soil will do:

```diff cane_creek.yaml
-  # missing_in_basin: stop    # or nearest: basin cells where the map has no
+  missing_in_basin: nearest   # or stop: basin cells where the map has no
```
```bash
casewright build cane_creek.yaml
```
```text
...
dhsvm: its own flow directions lead from every basin cell to a channel cell
...
wrote /home/you/own/output/standard_case
wrote /home/you/own/output/dhsvm
start DHSVM in that folder: DHSVM INPUT
```

From here it goes on as in section 3, with wader and DHSVM. What the repair is
worth: in the water year 2020 the DEM as it was leaves 7.5 mm on the ground of
Cane Creek and brings 303 mm into the channels, and the lowered one 0.3 and
310 mm.

## 8. When a build stops

A build writes nothing unless it can write all. It says what is wrong and what
to change. These are the common ones:

| the message has | what to do |
|---|---|
| `it is never overwritten` | give the case another `case.output_dir`, or remove the folder with the older one yourself |
| `is not true to area at the basin` | the system of `grid.crs` is for another place. Take the UTM zone of the basin |
| `no river drains the polygon's` | the DEM has no outlet for a basin like the polygon. Lay both on a map: the DEM has to hold the basin whole, and the polygon has to be one whole basin that ends at a stream |
| `the channel network breaks the outlet rule` | the channels do not leave the basin where the polygon ends, or leave it at more than one place. Most often the DEM is cut at the boundary; take one that reaches beyond it. The message names the settings that allow more |
| `DHSVM would leave water on the ground` | section 7, "The DEM needs a repair" |
| `Set soil.missing_in_basin to nearest`, and the same for the vegetation | section 7, "The soil map has holes" |
| `the forcing has gaps` | the weather lacks some hours. AORC has none for June 18, 2024, and in some places it lacks one variable for one to four days, as around the Chiwawa in July 1996, February and December 1998 and September 2006. `forcing.fill_gaps_up_to` fills gaps up to a length that you give, by straight lines: 25 is enough for that day in 2024, and 97 for four days. A line through a gap in the rain adds rain |
| `is the most that can be written` | DHSVM can take 1,000 stations, and each cell of AORC is one. That is a basin of 500 to 650 km2 |
| `cannot be metres` | the DEM is in another unit, or it has a value for missing data that the file does not declare |
| `the basin holds no channel cell` | `routing.channel_area_m2` is larger than the basin |

A download that breaks off can be started again with the same command. What
was fetched whole is kept.

## 9. Before you use a number

The [README](../README.md#the-new-preprocessor-casewright-in-development) has
the measurements behind these points, and the report on your case says which
of them it knows to hold there.

- **Let the start be forgotten.** Take nothing from the first year of a cold
  start, and better nothing from the first two.
- **Check the precipitation.** Behind a mountain range AORC can have far too
  little of it, and the build does not see that. On the Chiwawa, just east of
  the crest of the Cascades, it lacks 110 to 315 mm a year in the water years
  1992 to 2013
  ([issue #83](https://github.com/waveletswave/DHSVM_Stream_Toolkit_ThatWorks/issues/83)).
  A case with every default has a third less flow there than the gauge, and
  this is likely the larger part of the reason. No parameter gives back what
  the weather lacks. So before you look at the flow, take the sum for a year,
  which the build prints, and hold it against the
  [newest mean of PRISM](https://prism.oregonstate.edu/normals) and against a
  station in the basin. PRISM alone does not settle it: on the Chiwawa its last
  three means differ by 300 mm a year. Where there is a gauge, take its flow of
  many years from the precipitation. What is left has to be what such land
  evaporates. Where AORC is wrong, give the case the weather of stations or a
  grid of your own (`forcing.form`).
- **Do not compare years before and after 2016 with AORC.** Its terrain, and
  with it its temperature, changed there. In mountains its precipitation
  changed too, then and again about 2020. At Trinity, a snow station on the
  Chiwawa, it has 60% of what was measured in 2011 to 2015, 75% in 2016 to 2019
  and 102% in 2020 to 2024. On Camp Branch it has 98% of NOAA's grid nClimGrid
  in 1980 to 2015 and 79% in 2016 to 2022.
- **Nothing is calibrated.** The values of a soil and of a vegetation class
  come from tables, papers and one example of PNNL. A first case shows whether
  the input is in order, not how much water the basin has. The rest of what is
  missing on the Chiwawa is likely what the default conifers use too much: 559
  mm evaporate in a year, and the precipitation of PRISM less the flow of the
  gauge leaves 526 at most.
- **Look at the moisture threshold of the trees.** In soil that is drier than
  this number the stomata begin to close. The package has 0.3 m3/m3 for every
  overstory, from PNNL's example. Sandy loam holds 0.222 at field capacity and
  0.099 at the wilting point, so there trees never have more than 61% of their
  stomata open for long. The build says so only where the threshold is no
  higher than the wilting point. The case with which Camp Branch was studied
  has 0.15 (`vegetation.classes`, `moisture_threshold`). With a lower number
  the trees use more water.
- **The shadows of the terrain are left out.** On the Chiwawa, a basin with
  deep valleys, the snow then melts too early and too fast. In the mean of 22
  years PNNL's example has without its shadows 22% more flow in May, 45% more
  on the highest 1% of the days and 1% less in a year, and the Nash-Sutcliffe
  efficiency of its daily flow beside the gauge falls from 0.77 to 0.51. The 4
  and 7% more flow that the report on a case names are those of the water year
  1971 alone.
- **A land cover map does not show a fire.** Use `vegetation.burn` with a map
  of the burn severity and values of your own.
- **EF5 needs a calibration before its flow means anything**, most of all
  where snow lies or it rains for long.
- **Look at the terms of your data before you pass a report on.** It holds the
  places of the weather stations, their precipitation and the flow.

## 10. Without the rights of an administrator

On a shared computer or a cluster, load Python 3.11 or later, git, CMake and a
C and C++ compiler as modules, if it has them, and begin with the third line
of section 1. Otherwise [Miniforge](https://conda-forge.org/download/) puts
all of it into a folder of your own. With it, this stands in place of the
first four lines of section 1:

```console
conda create -n casewright -c conda-forge python=3.12 git make cmake gcc gxx binutils
conda activate casewright
```

In a new window, activate it again with the second line. For EF5, in place of
the first line of section 6:

```console
conda install -c conda-forge autoconf automake libtiff geotiff zlib
export CPPFLAGS="-I$CONDA_PREFIX/include"
export LDFLAGS="-L$CONDA_PREFIX/lib -Wl,-rpath,$CONDA_PREFIX/lib"
```
