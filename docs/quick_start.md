# Quick start

From an empty computer to a finished run of DHSVM: first on a small basin
whose files are in this repository, then on a basin of your own.

Forktail prepares the input of hydrological models. You give it the
boundary of a basin and one configuration file. For the conterminous United
States it downloads the elevations, the soil, the land cover and the weather.
It writes every file that DHSVM reads, and from the same case the input of
EF5/CREST. The models are programs of their own, and so is
[wader](https://github.com/waveletswave/wader), which looks for mistakes in
that input before a model runs.

1. [Install Forktail](#1-install-forktail)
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
reach `prd-tnm.s3.amazonaws.com` (elevations), `storage.googleapis.com`
(soil), `www.mrlc.gov` (land cover) and
`noaa-nws-aorc-v1-1-1km.s3.amazonaws.com` (weather). Everything on this page
was typed as it stands here into a new Ubuntu 24.04 and a new Ubuntu 26.04 on
2027-01-01 (`docs/audit/quick_start_2026_12_30.md`). macOS and Windows were not
tried.

**How to read it.** Type the boxes with commands from the top to the bottom,
in one window and beginning in an empty folder. A box with `-` and `+` is a
change in a file: the lines with `-` go, those with `+` come, and the others
show the place. The other boxes show what comes out, with `...` for what is
left out.

## 1. Install Forktail

```bash
sudo apt-get update
sudo apt-get install -y git python3-venv build-essential cmake
python3 -m venv forktail-env
. forktail-env/bin/activate
git clone https://github.com/waveletswave/forktail.git
pip install ./forktail
forktail --version
```
```text
...
forktail 0.1.0
```

It needs Python 3.11 or later. `pip install forktail` installs it as well; the
clone is here for the files of the first case. The first two lines are for
Ubuntu and need the rights of an administrator; section 10 has a way without
them. On Debian the two lines should be the same, but that was not tried.

The environment holds for this window. In a new one, or after a break, go to
the same folder and activate it again with `. forktail-env/bin/activate`.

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
commit `e6f333d`, for which Forktail writes, and builds it. The last line
that it prints says where the program is. The line with `export` is for
computers with CMake 4 or with GCC 14 and later, which refuse DHSVM as it is
written. Older ones do not mind it: with GCC 13 the program is the same, byte
by byte.

## 3. A first case

Camp Branch is a basin of 3.4 km2 in the mountains of North Carolina, under
forest. Its boundary is among the tests of this repository.

```bash
mkdir first
cd first
mkdir data
cp ../forktail/tests/fixtures/camp_branch/basin.geojson data/
forktail init camp_branch.yaml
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

The elevations are those of the U.S. Geological Survey (3DEP). It often puts
new surveys into its map. Name a day, and a build takes no file that is newer.
This day gives the numbers of this page:

```diff camp_branch.yaml
-  # as_of: 2026-12-18       # the map as it was on that day
+  as_of: 2026-12-18         # the map as it was on that day
```

Then add these lines at its end. They are for the report on the case: where
the answer of wader is, and how the boundary was made, which nobody but you
can know.

```yaml camp_branch.yaml
report:
  wader: wader.json
  preparation: >-
    basin.geojson is that of tests/fixtures/camp_branch in the repository of
    Forktail, whose README says how it was made
```

`validate` reads the configuration and looks for the files that it names. It
says all that is wrong at once, with the name of the setting.

```bash
forktail validate camp_branch.yaml
```
```text
camp_branch.yaml: ok
  case       camp_branch
  models     dhsvm
  dhsvm      cold start; clock UTC-5
  basin      /home/you/first/data/basin.geojson
  dem        3dep, as of 2026-12-18, kept in /home/you/first/cache
  grid       EPSG:32617, cell size 30 m
  soil       solus100, kept in /home/you/first/cache; layers 0.1, 0.3, 0.6 m
  soil depth formula, 2 to 6 m
  vegetation nlcd, the land cover of 2014, kept in /home/you/first/cache
  forcing    aorc, kept in /home/you/first/cache
  period     2014-10-01 00:00 to 2015-10-01 00:00 UTC, 8760 steps
  output     /home/you/first/output
```

`build` makes the case. The first time it downloads 1 GB, nearly all of it
weather, and keeps the 24 MB that it needs in the folder `cache`. A later
build takes them from there.

```bash
forktail build camp_branch.yaml
```
```text
dem: 3DEP of USGS, 1/3 arc-second, tile n36w084 of 2026-12-18; fetched on ... and kept in /home/you/first/cache
...
basin: 3806 cells, 3.43 km2; the polygon has 3.44 km2, overlap 97.7%
network: 34 reaches, 263 channel cells
outlet of reach 34: row 137 column 137, x 268515.0 y 3894495.0, 824.77 m, 3.425 km2
...
dhsvm: its own flow directions lead from every basin cell to a channel cell
soil: 1 class from SOLUS100, fetched on ...; of the basin sandy_loam 100.0%; layers 0.1, 0.3, 0.6 m
...
vegetation: 3 classes from Annual NLCD, the land cover of 2014, fetched on ...; of the basin deciduous_forest 68.4%, mixed_forest 31.6%, pasture 0.1%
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

### What the build did

The steps are the same for every basin. The figures show them for the Chiwawa
River basin in Washington, which is more than a hundred times as large: Camp
Branch has one class of soil and ten cells of weather.

**Terrain and channel network** (the lines `dem`, `basin`, `network` and
`outlet`). The elevations of 3DEP have cells of 1/3 arc-second, about 10 m. The
cells of the case have the size of `grid.resolution`, and a larger cell gets
the weighted mean. Flow follows the steepest descent to one of the eight
neighbors (D8), on a DEM whose depressions are filled for this step alone; the
model gets the DEM as it is. The basin is every cell upstream of the outlet,
and a channel begins where the drainage area reaches `routing.channel_area_m2`.

![Terrain and channel network of the Chiwawa River basin. (a) DEM and basin
boundary. (b) D8 flow direction in 63 cells. (c) Delineated basin with the
drainage area of every cell. (d) Channel
network.](./figures/terrain.png)

**Soil and vegetation** (the lines `soil` and `vegetation`). Map (a) has the
clay content and not the texture class, because nearly all of this basin is
sandy loam too. The values of a class can be set under `soil.classes` and
`vegetation.classes`; section 9 says which of them to check first.

![Soil and vegetation of the Chiwawa River basin. (a) Soil texture as clay
content. (b) Soil depth. (c) Land cover, with the six largest classes named.
(d) Leaf area index of evergreen forest, woody wetland and shrub in every
month.](./figures/ground.png)

**Meteorological forcing** (the line `forcing`). Every cell of AORC that serves
the basin becomes a station of DHSVM, at the mean elevation of the ground in
it.

![Meteorological forcing of the Chiwawa River basin. (a) Forcing grid with the
precipitation of two months. (b) Hourly forcing at one cell for eight days: air
temperature, relative humidity, wind speed, shortwave and longwave radiation,
and precipitation.](./figures/forcing.png)

### The run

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
  Total Inflow ...................        1692.863
...
  Total Outflow ..................        1665.505
...
  Storage Change .................        27.328
...
  Mass Error (mm).................        -0.029
END OF MODEL RUN
```

What came in is what went out and what stays in the soil, but for the last
number. It should be small beside the others.

## 4. Look at the flow

```bash
cd ../..
forktail report camp_branch.yaml
```
```text
not done: The flow beside another run or a gauge: the configuration names none to compare with, report.flows
Nothing that was looked at is out of order: 21 checks passed. 1 check was not done.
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
forktail build second.yaml
cd second/dhsvm
wader check dhsvm INPUT --json > ../../wader_second.json
~/.cache/wader/dhsvm/e6f333d/bin/DHSVM INPUT > dhsvm.log
cd ../..
forktail report second.yaml
```

This is the same year again, from the state that it left the first time. A
small program in `docs/examples` prints the runoff of both runs in mm for each
month. The first number is what drains through the outlet, in km2, from what
the build says.

```bash
python ../forktail/docs/examples/monthly_runoff.py 3.425 output second
```
```text
         output  second
2014-09     0.0     0.0
2014-10     9.2    22.0
2014-11    51.8    61.7
2014-12    76.9    79.2
2015-01   170.4   170.9
2015-02   105.4   105.5
2015-03   117.0   117.1
2015-04   136.6   136.6
2015-05   105.3   105.4
2015-06    44.3    44.3
2015-07    25.6    25.6
2015-08    14.0    14.0
2015-09     8.2     8.2
sum       864.7   890.4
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
forktail build both.yaml
cd both/ef5
wader check ef5 control.txt
~/.cache/wader/ef5/ac5b513/bin/ef5 control.txt > ef5.log
cd ../dhsvm
wader check dhsvm INPUT --json > ../../wader_both.json
~/.cache/wader/dhsvm/e6f333d/bin/DHSVM INPUT > dhsvm.log
cd ../..
forktail report both.yaml
```
```text
...
Result: 0 error(s), 0 warning(s) from 3 rule(s): 3 pass, 0 fail, 0 skipped, 0 not evaluated
...
Nothing that was looked at is out of order: 28 checks passed. 1 check was not done.
...
```

EF5 puts four warnings about the compression of its own output on the screen,
which do no harm. `both/report.html` has the flow of the two models on one
chart. EF5 gives 1,012 mm in the year where DHSVM gives 890, and that says no
more than that neither is calibrated. The numbers of EF5 are in
`both/ef5/output/discharge.csv`, in m3/s, with the time at which a step ends,
in UTC. EF5 adds to that file where it is there already, so delete it before
you start EF5 again in the same folder.

EF5 uses every core of the computer, and its threads wait for each other in
every step. Beside another program that makes it slow: on 4 cores a year of the
basin in section 7 takes it 20 seconds alone and 144 beside a DHSVM. So tell it
first how many cores are free, here 3 of 4, with `export OMP_NUM_THREADS=3`.
Then it takes 22 seconds beside the DHSVM, and the flow is the same.

## 7. A basin of your own

You need one file, the boundary, and nine settings. The example here is Cane
Creek near Orange Grove in North Carolina, 19.5 km2 of farm land and forest. It
was chosen without knowing what would come, and the build stops twice.
[`docs/examples`](./examples/) has its boundary.

**The boundary** can be in any vector format that GDAL reads and in any
coordinate system. It only picks the outlet. The basin is then every cell that
drains there, and the build stops where the two overlap by less than 90%. In
the United States
[StreamStats](https://www.usgs.gov/streamstats/identify-study-area-and-delineate-basin)
draws a boundary for a point on a stream and gives it as GeoJSON or shapefile.
(That is from its own page. It was not tried for this one.) For a gauge of the
U.S. Geological Survey the [NLDI](https://api.water.usgs.gov/docs/nldi/basin)
has one, at
`https://api.water.usgs.gov/nldi/linked-data/nwissite/USGS-02096846/basin?f=json`
with the number of your gauge in it. It ends where the stream reach of the
gauge ends, and that can be well below the gauge. So compare the area that the
build prints with the drainage area on the
[page of the gauge](https://waterdata.usgs.gov/monitoring-location/USGS-02096846/).
Of the 30 gauges that were tried, 26 have less than 8% between the two, and one
has 55%. Where the build stops because the outlet is some cells from the end
of the boundary, its message names the setting that allows it.

```bash
cd ..
mkdir own
cd own
mkdir data
cp ../forktail/docs/examples/cane_creek.geojson data/basin.geojson
forktail init cane_creek.yaml
```

**The elevations** come with the build. It takes them from the map of 3DEP
with cells of 1/3 arc-second, about 10 m, up to 2 km beyond the boundary, and
brings them to your grid. A larger cell gets a weighted mean, which makes the
slopes a little gentler. The map is made of tiles of one degree, and USGS puts
a new file in the place of a tile when it has a new survey there. Without
`dem.as_of` the build takes the newest, and its first line has the day to write
there for the same map again. Take that day and not today's, because some files
come months after the day in their name.

**A DEM of your own** does as well, with `map: file`; the comments under `dem`
show how. You need one outside the United States. It has to reach
beyond the basin on every side, by 1 km or more, so that it covers the cells of
the weather whole. Its elevations have to be in meters. Some states publish
theirs in feet, North Carolina
[for one](https://www.fisheries.noaa.gov/inport/item/66487). The build cannot
tell the two apart: it stops only at values below -500 and above 9,000. With
feet every slope comes out 3.28 times too steep. A DEM in NAD27 comes to lie 2
to 6 m off, because Forktail fetches no corrections for it. Bring it to NAD83
first.

**The settings:**

| setting | what to give |
|---|---|
| `case.name` | a name for the case |
| `basin.polygon` | your file |
| `grid.crs` | a system in meters that is true to area at the basin, such as its UTM zone. The zone is (longitude + 180) / 6, rounded up, and in the north its number is EPSG:32600 plus the zone. Here (-79.2 + 180) / 6 = 16.8 gives zone 17, `EPSG:32617` |
| `grid.resolution` | the size of a cell in m. DHSVM took half a minute for a year of Camp Branch, 3,806 cells of 30 m, and three minutes for one of Cane Creek, 21,679 cells. With cells of 10 m Cane Creek has nine times as many, and a year took half an hour. The flow is not the same either: 392 mm in that first year in place of 311 |
| `routing.channel_area_m2` | a channel begins where this area drains, so it says how many channels there are. The example has 0.05 km2, for a steep and wet basin. Compare the map in the report with the streams of a topographic map. Where that has many streams without a channel, the area is too large. The report also tests the area on the DEM, in part 3. That test knows the heights alone, so the map counts for more |
| `channels.hydraulic_geometry` | the region that the width and the depth of the channels are taken from; the file lists the seven |
| `vegetation.year` | the year of the land cover map, from 1985 on; before a fire or a clearing, if the case is for the time before it |
| `period` | the start and the end, in UTC. Begin at midnight of the clock below, which is 05:00 UTC for -75. The weather, AORC, begins in February 1979. Each year is about 1 GB to download, and up to four times that for a basin on an edge of the pieces in which NOAA keeps it |
| `models.dhsvm.time_zone_meridian` | the clock of DHSVM: -75 for Eastern, -90 for Central, -105 for Mountain and -120 for Pacific Standard Time |

Everything else has a value that lets a case run, and nothing of it is
calibrated for your basin (section 9). Outside the conterminous United States
the soil, the land cover and the weather have no data to download. There, give
your own: the comments under `soil`, `vegetation` and `forcing` show how. The
map of 3DEP has Alaska, Hawaii and Puerto Rico too, but no case was built there
yet.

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
-  # as_of: 2026-12-18       # the map as it was on that day
+  as_of: 2024-06-11         # the map as it was on that day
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
forktail build cane_creek.yaml
```
```text
dem: 3DEP of USGS, 1/3 arc-second, n37w080 of 2021-03-05, n36w080 of 2024-06-11; fetched on ... and kept in /home/you/own/cache
...
note: two tiles of the elevation map meet in the basin, and they are not of the same terrain: in 5,699 cells that both have they differ by 0.16 m in the median and 1.25 m at most, at x ... y .... There may be a step in the terrain along that line. Look at the channels there
forktail: DHSVM would leave water on the ground:
  - from 304 of the 21679 basin cells (1.40%) DHSVM's own flow directions, which it takes from the DEM, lead to no channel cell; their water would stay on the ground, in 9 places
  - x 665535.0 y 3984735.0: 116 cells; the water goes round in 2 of them
...
repair the DEM at these places, so that the water finds a way down to a channel, or raise routing.max_stranded_share from 0 to 0.0141 or more to go on anyway
```

**Two tiles that do not fit.** Cane Creek lies on both sides of 36 degrees
north, where two tiles of the map meet, and these are of two surveys. Most
neighbors agree to the millimeter, and these do not. The build says how far
they are apart and changes nothing. Here 0.16 m is little beside the 1.8 m by
which the ground falls from one cell to the next, in the mean. Where it is
more, a channel can follow the step: compare those near that line with a
topographic map.

**The DEM needs a repair.** In DHSVM water runs down the steepest way to a
neighbor of its cell, and it leaves the ground in the first cell that has a
channel. Where no neighbor is lower it stays, and DHSVM does not say where. It
may print `one grid cell has minor sink`, but it prints that for cells that
drain too, and not for every place where water stays. Most DEMs have such
places: level ground, a pond, a valley behind the embankment of a road, a valley
narrower than a cell. To fill them is not enough, because that
leaves level ground. `lower_dem.py` in `docs/examples` opens a way out of them.
It starts at the lowest cell of each place that the build has found, follows
the water of the case down to the first channel, and lowers those cells on the
way that are not below the one before. Parts (b) and (c) of the figure show the
largest of the nine places, the first one in the list above.

![Cells without drainage to a channel in the Cane Creek basin. (a) Their nine
locations. (b) Opposing flow directions: two cells that drain to each other.
(c) DEM correction: the elevation along the flow path, where one cell lowered
by 0.3 m connects them to the
channel.](./figures/undrained.png)

```bash
python ../forktail/docs/examples/lower_dem.py cane_creek.yaml data/dem_lowered.tif
```
```text
the water of 304 basin cells, 1.40% of the basin, stayed in 9 places
15 cells are lower now. The places, the deepest cut first:
  x 664635.0 y 3986655.0: 11 cells; 3 lower on the way from there, by 0.421 m at most
...
wrote data/dem_lowered.tif and data/dem_lowered_by.tif, which has how far each cell was lowered
write this in the configuration, in place of all that it has under dem:
...
```

**Look at these places before you go on**, first at those with a deep cut or
with many cells. The x and y are those that the build gives, and
`data/dem_lowered_by.tif` has every cell that was lowered; lay it over an
aerial photograph. Here they are valleys narrower than a cell: a DEM with cells
of 10 m has ground as low as that in 12 of the 15 cells, and less than half a
meter higher in the other 3. An embankment can be 10 m high, and to cut through
it is right as well, because the water passes below the road.

**Where water does stay, leave the DEM as it is.** For a sinkhole, a quarry or
a lake without an outlet run the program again, with another name for the new
DEM, and add `--leave X Y` with the two numbers of its line, once for each such
place. It then gives the share of the basin that has to be allowed with
`routing.max_stranded_share`. A channel of the case that crosses such a place
still carries its water away, and there is no way yet to end a channel there.
To see which places have one, lay the channels over the same photograph. The
build writes them to `output/standard_case/network.gpkg`, layer `reaches`.

**How much of the basin the build names is a first sign.** With cells of 30 m
and channels that begin at 0.1 km2, as here, 22 of 28 basins in hills and
mountains had less than 5%, and 31 of 34 in plains, dunes, lake country and
karst had more, up to 67%. The share grows with a finer DEM and with a larger
`routing.channel_area_m2`. With cells of 10 m, 19 of 28 had less than 10%, and
all of 32 had more. With channels that begin at 1 km2, and cells of 30 m, 21 of
28 had less than 16%, and 33 of 34 had more. The program goes by both, and
prints a note where there is more than most hills have. There the water may
well stay. Do not lower the DEM of such a basin before you know the land. This
is a sign and no proof. Gentle hills have more than steep ones: with cells of
10 m four basins on the Piedmont in Georgia had 24 to 31%, and Cane Creek,
which is on the Piedmont too, has 21%.

The package itself changes no DEM. This is your decision, so write it down
where the DEM is named. The new one is a file of your own, and the case knows
only from here what it was made of. So take the lines that the program has
printed at its end:

```diff cane_creek.yaml
-  map: 3dep                 # or file, below
-  as_of: 2024-06-11         # the map as it was on that day
+  map: file
+  path: data/dem_lowered.tif
+  source: '3DEP of USGS, 1/3 arc-second: elevation, in cells of 30 m, 15 of them lowered by up to 0.421 m with docs/examples/lower_dem.py of Forktail'
+  version: n37w080 of 2021-03-05, n36w080 of 2024-06-11
+  license: public domain; USGS asks to be named as the source of what is made from it
```
```bash
forktail build cane_creek.yaml
```
```text
...
forktail: SOLUS100: 79 cells of the basin, 0.4% of it, have no value. Set soil.missing_in_basin to nearest to give them the class of the nearest cell that has one
```

**The soil map has holes**, mostly at open water and bare rock. For a few
cells the nearest soil will do:

```diff cane_creek.yaml
-  # missing_in_basin: stop    # or nearest: basin cells where the map has no
+  missing_in_basin: nearest   # or stop: basin cells where the map has no
```
```bash
forktail build cane_creek.yaml
```
```text
...
dhsvm: its own flow directions lead from every basin cell to a channel cell
...
wrote /home/you/own/output/standard_case
wrote /home/you/own/output/dhsvm
start DHSVM in that folder: DHSVM INPUT
```

From here it goes on as in section 3, with wader and DHSVM. Before DHSVM runs,
give `period` a year or more, and the case another `case.output_dir`, because a
build overwrites nothing. Add the section `report` at the end of the
configuration as well, or the report says that it has no answer of wader.

**A mass error can be rounding.** For this one month DHSVM itself says, in
`output/dhsvm/output/Mass.Final.Balance`, that 1 mm does not add up, 0.9% of the
rain. No water is lost. DHSVM rounds when it adds up the water in all cells.
That error does not grow with the length of the run, but with the number of
cells and with the water in their soil: with cells of 10 m, nine times as many,
it reaches 7.7 mm on the way through a year. So the report takes this rounding
out before it judges. Here 0.002 mm are left, and the check is passed. The
report needs the state at the end for that. With `output.state_at_end: false`
it can only say how large the rounding may be, and the check is not done. What
was tried, and what this does not see, is in the
[record](audit/mass_error_2026_12_31.md).

What the repair is worth: in the water year 2020 the DEM as it was leaves
4.1 mm on the ground of Cane Creek and brings 307 mm into the channels, and the
lowered one 0.3 and 311 mm.

**The report asks for a look at a map.** It says `not done` of the area at which
channels begin, here 0.1 km2. The streams at the heads drop 7 m in the mean and
the larger ones 13 m. That can mean that channels begin too high on the slopes,
and the report suggests more than 0.2 km2 (part 3 has the numbers). But the test
behind that knows the heights alone. The USGS has mapped 1.70 km of streams for
each km2 of this basin, in its
[National Hydrography Dataset](https://www.usgs.gov/national-hydrography/national-hydrography-dataset).
The case has 2.04 km of channels for each km2, and with 0.2 km2 it would have
1.45, fewer than the map. Such maps leave out many small streams, so 0.1 km2
stays. The choice is yours. If you take another area, take it before the repair,
which lowers cells only down to the first channel.

**NLDAS-2, another weather to download.** It is the hourly weather since 1979
that NASA and NOAA drive their land surface models with, in cells of about 12
km. Cane Creek lies in two of them, Camp Branch in one. A year is not 2 MB for
each cell, where AORC takes 1 GB, so a case of many years is built in minutes.
NASA gives the data to everybody who signs in. Make a free account at
[NASA Earthdata](https://urs.earthdata.nasa.gov) and there, under *Generate
Token*, a token. Give it to the terminal in which you build:

```console
read -rs EARTHDATA_TOKEN && export EARTHDATA_TOKEN
```

Press the enter key, paste the token and press it again. The terminal shows
nothing of it and keeps it out of its history. It is gone when you close the
window, and NASA ends it after 60 days. Write it into no file, because a
configuration and a case are passed on. A build that finds the weather in
`cache` needs none. The computer has to reach `api.giovanni.earthdata.nasa.gov`
and `ldas.gsfc.nasa.gov`. Then put `form: nldas2` in the place of `form: aorc`.

- **When to take it.** For a first look at many years, and to see how much your
  result hangs on the precipitation, which the two have from other sources since
  2002. It is no second opinion on the rest: AORC takes that from NLDAS-2 in most
  years.
- **Hold its precipitation against a gauge before you use the flow.** On the
  Chiwawa, just east of the crest of the Cascades, it has 1,059 mm a year, and the
  river alone carries 1,076 mm away. The README says how to look for that, under
  "What to know before the first run". Where snow lies, hold the snow against a
  station too: on the Chiwawa DHSVM has about half as much of it as with AORC.
- **Look at the line on the heights.** The temperature is that at the mean height
  of a cell of about 12 km. DHSVM and EF5 bring it to the ground by
  `temperature_lapse_rate`. The build says how far the basin lies from there,
  and how much each degC per km is worth.
- **Do not trust the rain of single hours too far.** Its days are measured at
  gauges, and its hours are shared out after radar or satellites.
- **Do not compare days of the flow from November 2 to December 31, 2007.** The
  rain of these weeks comes four days late in the whole country. The build says
  so, and it also says when your period goes over July 1996 or January 2012,
  when NASA and NOAA began to make the rain in another way.

What was measured is in [the record](audit/nldas2_2027_01_01.md).

## 8. When a build stops

A build writes nothing unless it can write all. It says what is wrong and what
to change. These are the common ones:

| the message has | what to do |
|---|---|
| `it is never overwritten` | give the case another `case.output_dir`, or remove the folder with the older one yourself |
| `is not true to area at the basin` | the system of `grid.crs` is for another place. Take the UTM zone of the basin |
| `3DEP has no elevation` | the polygon lies in another country or in the sea, or a part of it does. Give a DEM of your own, with `dem.map: file` |
| `3DEP has no file of the tile` | `dem.as_of` is a day before the first file of that tile. The message has the day of the first |
| `no river drains the polygon's` | the DEM has no outlet for a basin like the polygon. Lay both on a map: the DEM has to hold the basin whole, and the polygon has to be one whole basin that ends at a stream. In karst and in dunes a good boundary can stop here too, because the basin there depends on where the DEM ends. If you accept what the message says of the overlap, `routing.min_overlap` allows it |
| `the channel network breaks the outlet rule` | the channels do not leave the basin where the polygon ends, or leave it at more than one place. A DEM of your own is most often cut at the boundary; take one that reaches beyond it. The message names the settings that allow more |
| `DHSVM would leave water on the ground` | section 7, "The DEM needs a repair" |
| `Set soil.missing_in_basin to nearest`, and the same for the vegetation | section 7, "The soil map has holes" |
| `the forcing has gaps` | the weather lacks some hours. AORC has none for June 18, 2024, and in some places it lacks one variable for one to four days, as around the Chiwawa in July 1996, February and December 1998 and September 2006. `forcing.fill_gaps_up_to` fills gaps up to a length that you give, by straight lines: 25 is enough for that day in 2024, and 97 for four days. A line through a gap in the rain adds rain |
| `is the most that can be written` | DHSVM can take 1,000 stations, and each cell of AORC is one. That is a basin of 500 to 650 km2. NLDAS-2, whose cells are larger, serves the 446 km2 of the Chiwawa with 12 |
| `EARTHDATA_TOKEN has no token`, or `NASA's service turns the request down` | the weather of NLDAS-2 needs a token of NASA, and one ends after 60 days; section 7, "NLDAS-2, another weather to download" |
| `cannot be meters` | the DEM is in another unit, or it has a value for missing data that the file does not declare. Only values below -500 and above 9,000 are seen, so a DEM in feet is noticed only in high mountains |
| `the basin holds no channel cell` | `routing.channel_area_m2` is larger than the basin |

A download that breaks off can be started again with the same command. What
was fetched whole is kept.

## 9. Before you use a number

The [README](../README.md#what-to-know-before-the-first-run) has
the measurements behind these points, and the report on your case says which
of them it knows to hold there.

- **Let the start be forgotten.** Take nothing from the first year of a cold
  start, and better nothing from the first two.
- **Check the precipitation before you look at the flow.** Behind a mountain
  range AORC can have far too little of it. The build does not see that, and no
  parameter gives back what the weather lacks.
  - *With a gauge.* Take its mean flow of many years from the precipitation of
    the same years. What is left has to be what such land evaporates. A flow in
    m3/s times 31,557.6 and divided by the area in km2 is mm a year. On the
    Chiwawa, just east of the crest of the Cascades, AORC has 1,288 mm a year
    in the water years 1992 to 2013, and 1,076 mm go through the gauge. The 212
    mm between them are half of what two basins nearby evaporate, 424 and 485
    mm ([USGS](https://pubs.usgs.gov/sir/2007/5007/table2.html), the Naches and
    the upper Yakima). A case with every default has a third less flow there
    than the gauge, and this is likely the larger part of the reason
    ([issue #83](https://github.com/waveletswave/forktail/issues/83)).
  - *Without one.* Build a case of whole years, and hold the mm a year that
    the build prints against those of
    [PRISM](https://prism.oregonstate.edu/explorer) for the same months, and of
    [stations nearby](https://www.ncei.noaa.gov/products/land-based-station/global-historical-climatology-network-daily).
    For any other period they are not the sum of a year, but what fell in it,
    scaled to one. One year says little beside a mean of 30 years: those 22
    years of AORC lie between 735 and 1,751 mm. PRISM alone does not settle it
    either. On the Chiwawa its newest mean is 110 mm a year above AORC and its
    oldest 315 mm.

  Where AORC is wrong, scale its precipitation to the monthly totals of PRISM
  (`forcing.monthly_precipitation: prism`), or give the case the weather of
  stations or a grid of your own (`forcing.form`). [Scaling precipitation to
  PRISM monthly totals](./precipitation.md) shows what the first does on the
  Chiwawa, and where it helps and where it does not. Whether PRISM is right a
  gauge has to say here too.
- **Do not compare years before and after 2016 with AORC.** Its terrain, and
  with it its temperature, changed there. In the two mountain basins that were
  looked at its precipitation changed too, then and again about 2020. At
  Trinity, a snow station on the Chiwawa, it has 60% of what was measured in
  the calendar years 2011 to 2015, 75% in 2016 to 2019 and 102% in 2020 to
  2024. On Camp Branch it has 98% of NOAA's grid nClimGrid in 1980 to 2015 and
  79% in 2016 to 2022, while at three stations in the valleys around it nothing
  fell like that. Scaled to PRISM the step of 2016 is smaller, but PRISM has
  steps of its own ([how large](./precipitation.md)).
- **Nothing is calibrated.** The values of a soil and of a vegetation class
  come from tables, papers and one example of PNNL. A first case shows whether
  the input is in order, not how much water the basin has. The default conifers
  probably use too much water. On the Chiwawa 559 mm evaporate in a year with
  the weather of AORC and 683 mm with that of PNNL's example, where models of
  two basins nearby have 424 and 485 mm ([the comparison with the
  gauge](audit/chiwawa_gauge_2026_12_30.md)).
- **Look at the moisture threshold of the trees.** In soil that is drier than
  this number the stomata begin to close. The package has 0.3 m3/m3 for every
  overstory, from PNNL's example. Sandy loam holds 0.222 at field capacity and
  0.099 at the wilting point, so there trees never have more than 61% of their
  stomata open for long. The build says so only where the threshold is no
  higher than the wilting point. The case with which Camp Branch was studied
  has 0.15 (`vegetation.classes`, `moisture_threshold`). With a lower number
  the trees use more water.
- **Slope, aspect and shadows do not change the sunlight.** Every cell gets the
  sunlight of flat, open ground, a north slope as much as a south slope and the
  floor of a valley as much as a ridge. So on a single slope the snow melts at
  another time than in the field. The flow of a whole basin changes little,
  because the light that one slope lacks falls on another. On the Chiwawa, a
  steep basin of 446 km2, to leave this terrain shading out changes the flow of
  a year by at most 1.4% with the default values, in the mean of 6 or 22
  years, and takes 4 to 7% off the flow of May ([the comparison with the
  gauge](audit/chiwawa_gauge_2026_12_30.md)). A small basin can face one way as
  a whole: Camp Branch, 3.4 km2 that face southeast, has 2% more flow in a year
  without it, and with the light turned as if it faced north 3 to 5% less. In
  small streams with snow the season moves: more than a quarter of those on the
  Chiwawa that drain 1 to 10 km2 have over 20% more or less flow in May of the
  water year 1971, but at most 4% in the year (with the values of PNNL's
  example, [the record on terrain
  shading](audit/terrain_shading_2026_12_30.md)). DHSVM can take maps for this,
  but the package makes none, and those that PNNL's programs make lose a tenth
  of the sunlight.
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
all of it into a folder of your own. It has to reach `conda.anaconda.org`. With
it, this stands in place of the first four lines of section 1:

```console
conda create -n forktail -c conda-forge python=3.12 git make cmake gcc gxx binutils
conda activate forktail
```

In a new window, activate it again with the second line. Do not add the package
`proj-data`: it gives a slightly other case. For EF5, in place of the first line
of section 6:

```console
conda install -c conda-forge autoconf automake libtiff geotiff zlib
export CPPFLAGS="-I$CONDA_PREFIX/include"
export LDFLAGS="-L$CONDA_PREFIX/lib -Wl,-rpath,$CONDA_PREFIX/lib"
```
