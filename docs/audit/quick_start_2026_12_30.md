# The user guide, followed on a new computer (T24, issue #84), 2026-12-30

`casewright` 0.1.0.dev0 at the commit of this record, wader `ca3fdf2`,
DHSVM-PNNL `e6f333d`, EF5 `ac5b513`. Pages: `docs/quick_start.md` and
`docs/adding_a_model.md`. Scripts in `scripts/acceptance/`:
`t24_quick_start.py`, `t24_boundary.py`, `t24_repair.py`, `t24_landscapes.py`
and `t24_mass_error.py`; tables in `quick_start_2026_12_30/`. Public data only.

`casewright` is the name that Forktail had until January 1, 2027.

Brought up to date on 2026-12-31, after the two reviews of pull request #85 and
the one of #90. What is marked with (review) was measured in them and not
repeated here. The last walk before version 0.1 was added on 2027-01-01.

All but that walk was made with the DEM that the page let its reader download,
of 1 arc-second for cells of 30 m. Since T26 the build takes the elevations from
the map of 1/3 arc-second. The page, `t24_repair.py` and `t24_landscapes.py`
changed with it, and their new numbers are in `dem_2026_12_31.md`.

## The quick start on a new computer

`t24_quick_start.py write` takes the boxes out of the page in their order and
makes a script of them that types the commands and changes the files. Nothing
is added, and a change whose place is not in the file exactly once fails. The
script ran in the home folder of a new user, in a container made from the
plain image of Ubuntu with `sudo` in it. Before the first line there was no
Python, no git and no compiler. `t24_quick_start.py check` then holds what
came out beside what the page shows, character by character but for `...`.

| section of the page | Ubuntu 24.04, s | Ubuntu 26.04, s |
|---|---|---|
| 1. install | 121 | 78 |
| 2. build DHSVM, install wader | 10 | 9 |
| 3. a first case: build with downloads, wader, one year of DHSVM | 79 | 73 |
| 4. the flow and the report | 1 | 2 |
| 5. a second case from the state of the first | 31 | 31 |
| 6. build EF5, a case for both models, one year of each | 98 | 109 |
| 7. a basin of one's own | 36 | 34 |
| all | 376 | 336 |

4 cores, 15 GB of memory, in a data center, so the downloads are fast. Python
3.12.3, CMake 3.28.3 and GCC 13.3.0 in the first system, Python 3.14.4, CMake
4.2.3 and GCC 15.2.0 in the second.

In both every command ended with status 0, but for the two builds of section
7 of which the page says that they stop, and all that the page shows came out.
wader had no error and no warning in 40 rules for DHSVM and 3 for EF5. The
runoff of every month was the same in both systems to 0.1 mm.

Two things are not as on the computer of a reader. The clone of this
repository came from the branch of this record, because the page is not on
`main` before it is merged. And the container reached the network through a
proxy, whose certificate it was given.

These are the walks of 2026-12-31, from the commit `345db14`. The commands of
the page and what it shows have not changed since. Some messages of
`lower_dem.py` have, and it prints and writes for Cane Creek what it did in
both walks, byte for byte (by hand). An earlier form of the page, with the
first form of `lower_dem.py`, went through on 2026-12-30, twice on Ubuntu 24.04
and once on 26.04. The review typed that form in two new systems of its own,
and all 15 boxes that show what comes out agreed there too (review).

On 2027-01-01, when the repository had its new name, the page went through once
more as it stands, with the clone from `github.com/waveletswave/forktail` and
`main` at `a3df55d`: 276 s on Ubuntu 24.04 with Python 3.13.18, where the
compilers were there already. `report_again.py` finds every number of its
three reports again, 1,169, 1,183 and 1,356.

The very first walk found four boxes that did not show what comes out: the
number of checks in two reports, the water balance that DHSVM puts on the
screen, and the numbers of the second basin, which had been made with a
slightly larger DEM. No command failed.

## The last walk before version 0.1

On 2027-01-01 the page was typed into new systems once more, because T19, T23,
T26 and T27 had changed it and the package had its new name. This time nothing
was replaced: the clone came from the address that the page names,
`https://github.com/waveletswave/forktail.git`, at `a3df55d`. Only the proxy of
the network and its certificate are not as at a reader's. The third walk went
the way of section 10, with Miniforge, for the first time. It needed the change
that is described below the table, so its clone is that of the change.

| section of the page | Ubuntu 24.04, s | Ubuntu 26.04, s | Ubuntu 24.04 without an administrator, s |
|---|---|---|---|
| 1. install | 81 | 65 | 51 |
| 2. build DHSVM, install wader | 9 | 9 | 9 |
| 3. a first case: build with downloads, wader, one year of DHSVM | 78 | 73 | 75 |
| 4. the flow and the report | 2 | 1 | 1 |
| 5. a second case from the state of the first | 30 | 30 | 30 |
| 6. build EF5, a case for both models, one year of each | 100 | 108 | 96 |
| 7. a basin of one's own | 34 | 31 | 32 |
| all | 334 | 317 | 294 |

The programs of the first two systems are those of the walks above. The third
had conda 26.11.0, Python 3.12.16, GCC 16.2.0 and CMake 4.5.1, all of
conda-forge; to fetch and install Miniforge itself is not in its 51 s. In each
of the three every command ended with status 0, but for the two builds that have
to stop, and all that the page shows came out. The flow of DHSVM in the first
and in the second case and in the month of Cane Creek is the same in all three,
byte for byte, and so is that of EF5.

**A setting of conda changed a case, or stopped its build.** With `main` at
`a3df55d` the walk with Miniforge stopped in section 6, at `forktail build
both.yaml`, with `Reprojection failed, err = 4099`. The libraries for EF5 had
brought the package `proj` of conda-forge into the environment. Where that is
installed, `conda activate` sets `PROJ_NETWORK=ON`. Every PROJ, also the one in
the wheels of rasterio and pyproj, then fetches grids from cdn.proj.org for the
way from NAD83, the system of the maps, to WGS 84. The network of these walks
does not reach that address. With `PROJ_NETWORK=OFF` the same command went
through.

Where the address can be reached the build did not stop, but gave a slightly
other case. This was measured with the package `proj-data` 1.26 of conda-forge,
which holds these grids as files (by hand):

| | as on the page | with the grids |
|---|---|---|
| Camp Branch: shift of the maps | none | 0.05 m |
| elevation of a cell | | 0.02 m other (root of the mean square), 0.06 m at most |
| cells with another flow direction | | 5 of 5,760 |
| flow of the year | | 0.004% less |
| Cane Creek: shift of the maps | none | 0.30 m |
| cells of the basin | 21,679 | 21,680 |
| channel cells | 1,131 | 1,127 |
| cells whose water stays on the ground | 304 in 9 places | 284 in 8 places |
| cells that the repair lowers | 15 | 14 |

At four more places, in Maine, Colorado, Arizona and on the Chiwawa, the shift
is 0.17 to 0.24 m (by hand). Neither case is wrong. The elevation map itself
lies 4.6 m off the maps of 1 m in the median of 19 places
(`dem_2026_12_31.md`). But the same configuration gave two cases, and the
manifest did not say why.

So Forktail turns this network off for its own process
(`src/forktail/__init__.py`, `tests/test_coordinates.py`). Every installation
gives the case that one from pip has always given. The third walk shows it where
the address cannot be reached. For the other case a small server on the same
computer stood in for cdn.proj.org (by hand). `main` asks it for
`us_noaa_nchpgn.tif`, and in Cane Creek 284 cells have no way to a channel. The
changed package asks it for nothing, and it is 304. Two limits stay:

- A DEM of the user in NAD27 lies 2.2 to 6.1 m off at the same six places (by
  hand), where the grids would put it right. Without conda that was so before.
- Where the grids are installed as files, with `proj-data`, PROJ still takes
  them.

**After the last box** the month of Cane Creek went on as the page says, with
wader, DHSVM and the report (by hand). All three systems gave the same numbers:

- wader had no error and no warning in its 40 rules.
- In DHSVM's own balance 0.985 mm of 112.871 do not add up, 0.9%. The report
  takes the rounding out, 0.002 mm are left, and the check is passed. The page
  had 0.001 mm, which was right for the DEM from before T26.
- Of the area at which channels begin the report says `not done`. |t| is 4.17:
  58 streams of order 1 drop 6.8 m in the mean and 15 larger ones 13.1 m. It
  suggests more than 0.2 km2. The case has 39.8 km of channels on 19.51 km2,
  which are 2.04 km for each km2. All of this is as on the page.
- The report also says that it has no answer of wader, because the configuration
  of Cane Creek has no section `report`. The page did not ask for one. It does
  now.

EF5 gives 1,011.6 mm in the year of section 6. The page had 1,010 and has 1,012
now. No command of the page, and no file that the package wrote, has the name
from before.

## Compilers

| system | CMake | GCC | DHSVM as it is written | EF5 as it is written |
|---|---|---|---|---|
| Ubuntu 24.04 | 3.28.3 | 13.3.0 | builds | builds |
| Ubuntu 24.04 with its package `gcc-14` | 3.28.3 | 14.2.0 | GCC stops at a function without a type and at one that is not declared (`DHSVM/program/fixroads.c:18`, `:48`), and where a pointer is set from a number (`DHSVM/sourcecode/DHSVMChannel.c:107`, the classes of roads, the misplaced parenthesis in PLAN.md section 4) | not tried |
| Debian 13 (review) | 4.5 | 14.2 | stops, and with `CMAKE_POLICY_VERSION_MINIMUM` alone it stops too | not tried |
| Ubuntu 26.04 | 4.2.3 | 15.2.0 | CMake stops: "Compatibility with CMake < 3.5 has been removed". With `CMAKE_POLICY_VERSION_MINIMUM=3.5` GCC stops at a function without a type and at one that is not declared (`DHSVM/program/fixroads.c:18`, `:48`) | builds |
| conda-forge on Ubuntu 24.04 | 4.5.1 | 16.2.0 | the same | GCC stops at `-Werror=unused-but-set-variable` (`CRESTModel.cpp:287`, `CRESTPhysModel.cpp:354`) |

The page therefore sets `CMAKE_POLICY_VERSION_MINIMUM=3.5` and
`CFLAGS="-std=gnu17 -fpermissive"` before DHSVM is built and
`CXXFLAGS="-g -O2 -Wno-error"` before EF5 is. With them each builds wherever
it was tried. Where they are not needed they change nothing: on Ubuntu 24.04
the program of DHSVM is the same byte for byte with and without them, and that
of EF5 has the same machine code (run). `-Wno-implicit-function-declaration`,
of which the script of wader speaks, is not enough for GCC 14 and 15.

## A basin of one's own

Two basins were taken before anything was known of how they would go. Boundary
from the 1/3 arc-second DEM of 3DEP by `t24_boundary.py`, case from that of 1
arc-second on cells of 30 m, `pyflwdir`.

| | Cane Creek, North Carolina | Black Gore Creek, Colorado |
|---|---|---|
| gauge, published area | USGS 02096846, 7.54 mi2 | USGS 09066000, 12.5 mi2 |
| `grid.crs`, `time_zone_meridian` | EPSG:32617, -75 | EPSG:32613, -105 |
| `routing.channel_area_m2` | 100,000 | 50,000 |
| `channels.hydraulic_geometry` | `appalachian_highlands` | `rocky_mountain_system` |
| first build | stops: 515 of 21,675 cells (2.38%) lead to no channel, in 11 places | stops: 283 of 36,068 cells (0.78%), in 3 places |
| `lower_dem.py` | 17 cells lower, at most 0.58 m, 4,248 m3 in all | 4 cells lower, at most 9.01 m, 9,988 m3 in all |
| second build | stops: SOLUS100 has no value in 79 cells | stops: SOLUS100 has no value in 115 cells |
| third build, `missing_in_basin: nearest` | 21,675 cells, 108 reaches | 36,077 cells, 361 reaches |

So a user meets both stops at once on a basin that nobody has prepared, and
the page leads through them. The basin can change by a few cells after the
repair, because the new DEM is filled and routed again. On Black Gore Creek it
gained 9.

**What the repair is worth** (`t24_repair.py`, `repair.csv`): Cane Creek in the
water year 2020, from a cold start, with the DEM as it is (and
`max_stranded_share: 0.03`) and with the lowered one. The page had another
repair at first. It followed the water of every cell down to the outlet and
lowered each that was not below the one before. But DHSVM takes the water off
the ground in the first cell that has a channel (`DHSVMChannel.c:240-251`,
source), so what lies below that needs no repair. The review found this, and
the program now starts at the places where water stays and ends at the first
channel.

| | as it is | first form | as it is now |
|---|---|---|---|
| cells that are lower | | 172 | 17 |
| of them with a channel | | 141 | 3 |
| the deepest cut, m | | 2.08 | 0.58 |
| volume, m3 | | 44,156 | 4,248 |
| slopes of the channels | 0.0021 to 0.0602 | 0.0025 to 0.0499 (review) | 0.0021 to 0.0602 |
| errors of wader | 11, `DHSVM-NET-014` | 0 | 0 |
| precipitation, mm | 1,483.05 | 1,483.05 | 1,483.05 |
| into the channels, mm | 302.7 | 309.7 | 309.6 |
| left on the ground at the end, mm | 7.46 | 0.27 | 0.27 |
| mass error, mm | 1.22 | 1.22 | 1.22 |

On Black Gore Creek it is 4 cells in place of 174, 9.01 m at most in both.

**64 basins in 16 regions** (`t24_landscapes.py`, `landscapes_*.csv`). The
program changes the user's own data, so it was tried where the land is not like
that of the two examples. The regions are those of the review. In each the
script draws the four largest basins of at most 60 km2 from the 1 arc-second
DEM, 46,113 to 66,666 cells of 30 m, and again from the 1/3 arc-second DEM,
351,320 to 599,991 cells of 10 m. The table is that of `pyflwdir`, the engine
that the package takes by default.

| region | 30 m: cells whose water stays, % | places | cells lowered, % at most | deepest cut, m | 10 m: cells whose water stays, % | places | cells lowered, % at most | deepest cut, m |
|---|---|---|---|---|---|---|---|---|
| Basin and Range, Nevada | 0.0 to 0.2 | 0 to 3 | 0.02 | 0.5 | 0.1 to 0.5 | 1 to 18 | 0.02 | 4.3 |
| Rocky Mountains, Colorado | 0.1 to 1.6 | 1 to 24 | 0.09 | 9.0 | 2.3 to 6.5 | 59 to 391 | 0.21 | 10.0 |
| land with quarries, Pennsylvania | 0.0 to 3.1 | 1 to 31 | 0.12 | 10.7 | 6.0 to 16.4 | 222 to 549 | 0.31 | 16.4 |
| Palouse, Washington | 0.4 to 1.3 | 4 to 7 | 0.03 | 5.5 | 3.2 to 7.6 | 79 to 142 | 0.07 | 2.5 |
| mountains with mines, West Virginia | 0.5 to 1.9 | 7 to 22 | 0.11 | 33.5 | 4.7 to 9.0 | 134 to 329 | 0.18 | 37.7 |
| Sierra Nevada, California | 0.1 to 3.1 | 2 to 26 | 0.08 | 4.1 | 2.2 to 7.2 | 43 to 214 | 0.13 | 5.6 |
| Piedmont, Georgia | 2.4 to 9.3 | 23 to 65 | 0.31 | 8.1 | 18.6 to 31.3 | 439 to 907 | 0.97 | 13.0 |
| lakes, Maine | 3.8 to 9.1 | 49 to 93 | 1.08 | 2.4 | 11.5 to 23.9 | 463 to 876 | 1.46 | 5.0 |
| Mississippi valley, Louisiana | 2.2 to 17.2 | 31 to 205 | 0.61 | 5.9 | 28.3 to 49.1 | 870 to 1,857 | 0.78 | 6.0 |
| coastal plain, North Carolina | 10.7 to 37.5 | 150 to 755 | 2.97 | 1.6 | 45.7 to 76.1 | 2,740 to 11,906 | 7.55 | 3.1 |
| farm land, Iowa | 16.0 to 30.2 | 207 to 441 | 1.79 | 6.4 | 34.2 to 56.0 | 1,136 to 2,652 | 2.41 | 7.1 |
| karst, Kentucky | 8.8 to 57.1 | 106 to 772 | 14.03 | 36.0 | 22.6 to 76.7 | 643 to 2,949 | 14.01 | 29.4 |
| lakes, Minnesota | 29.9 to 38.5 | 316 to 432 | 4.51 | 11.4 | 54.7 to 64.8 | 2,517 to 4,212 | 4.74 | 14.2 |
| karst, Florida | 33.0 to 54.9 | 421 to 518 | 3.61 | 29.4 | 64.8 to 70.0 | 2,564 to 4,714 | 7.93 | 33.8 |
| potholes, North Dakota | 34.4 to 47.3 | 276 to 575 | 4.01 | 9.7 | 51.5 to 67.5 | 1,250 to 2,785 | 4.56 | 9.2 |
| Sand Hills, Nebraska | 28.8 to 47.6 | 363 to 536 | 6.16 | 11.9 | 64.7 to 74.8 | 3,489 to 4,019 | 9.85 | 14.6 |

With cells of 30 m water stays somewhere in 61 of the 64, with cells of 10 m in
all. After one run of the program the check of the build finds none in any of
them, and no cell is lower but on the ways that the program names. In 25 of 30
m and 41 of 10 m the water then stayed at places where it had not before,
because with a lower DEM a channel can begin elsewhere. The program looks for
these by itself.

With the flow directions of GRASS (`--engine grass`) the script draws other
basins on flat land, 64 again, on cells of 30 m. Water stays in fewer of their
cells: 3.5% at most in hills and mountains, and 1.6 to 34.6% in the other land.
All but one can be built after one run. In that one, among the lakes of
Minnesota, the river leaves the basin elsewhere once the DEM is lower, and the
build would stop at the polygon. The program says so and writes nothing. GRASS
was not tried with cells of 10 m.

The program finds a way out of a sinkhole as well as out of a pond behind a
road, and it cannot tell them apart. That is why the page gives a sign for
where to stop, for each size of a cell. The first seven rows of the table above
are the hills and mountains, and channels begin at 0.1 km2.

| water stays in | hills and mountains | the other land |
|---|---|---|
| more than 5% of the cells of 30 m | 1 of 28 | 34 of 36 |
| the same, with GRASS | 0 of 28 | 31 of 35 |
| more than 5% of the cells of 10 m | 16 of 28 | 36 of 36 |
| more than 10% of the cells of 10 m | 6 of 28 | 36 of 36 |
| more than 20% of the cells of 10 m | 3 of 28 | 33 of 36 |

So the 5% that the page had for every grid hold for cells of 30 m alone. A
finer DEM shows more of the small dams and hollows, in hills too. With cells of
10 m the page and the program take 10%, which leaves out none of the other
land. Cane Creek, on the Piedmont, has 2.4% with cells of 30 m, and 20.9% in
142 places with cells of 10 m, where 375 of 195,232 cells were lowered, by 1.69
m at most (by hand).

**Where channels begin** changes the sign as well (found by the second review).
With fewer channels water has to run farther over the ground, and more of it
comes to a place where it stays. The table has the same basins with other
values of `routing.channel_area_m2` (`--channel`, `landscapes_*_AREA.csv`; with
cells of 10 m the cells were only counted, `--count`), and Cane Creek (by
hand). 0.05 km2 is the value of `casewright init`, and 0.1 that of the page.

| cells | channels begin at, km2 | hills and mountains, median, % | the other land, median, % | the limit | hills above it, of 28 | other land above it, of 36 | Cane Creek, % |
|---|---|---|---|---|---|---|---|
| 30 m | 0.05 | 0.5 | 20.5 | 4% | 1 | 30 | 1.3 |
| 30 m | 0.1 | 0.7 | 30.1 | 5% | 1 | 34 | 2.4 |
| 30 m | 0.5 | 3.2 | 54.4 | 11% | 3 | 36 | 11.8 |
| 30 m | 1 | 6.1 | 63.1 | 16% | 5 | 36 | 28.6 |
| 10 m | 0.05 | 4.1 | 47.5 | 7% | 5 | 36 | 10.3 |
| 10 m | 0.1 | 6.5 | 57.3 | 10% | 6 | 36 | 20.9 |
| 10 m | 0.5 | 15.1 | 77.1 | 22% | 6 | 36 | 34.7 |
| 10 m | 1 | 25.3 | 83.0 | 32% | 8 | 35 | 55.9 |

The 5% would not do for all rows: with cells of 30 m, 10 of the 28 basins in
hills and mountains have more than that if channels begin at 0.5 km2, and 15 if
they begin at 1 km2. So the program takes the 5 and the 10% times the root of
the area in units of 0.1 km2, in whole percent. That is the limit in the table.
The root was read off these counts. In no row does it put more than three
basins more on the wrong side than the best limit for that row would. With
cells of 30 m the repair was made with each of the four areas, and after one
run every one of the 64 can be built each time.

**Some of these basins are not whole.** The DEM of a region ends at the edge of
its square, and 41 of the 64 basins of 30 m go on beyond it (found by T27, by
hand). That does not change what the program does in them, but a share of such a
basin is not that of the whole one. So 58 whole ones were drawn in the same
squares. In them the limits put 6, 3, 3 and 5 on the wrong side, for channels
that begin at 0.05, 0.1, 0.5 and 1 km2, and in the table it is 7, 3, 3 and 5 of
64. With cells of 10 m and 0.1 km2 it is 6 of 57, and 6 of 64 in the table (by
hand). The whole basins that T26 drew on the new map are in
`dem_2026_12_31.md`. There it is 8, 9, 7 and 8 of 62, and 9 of 60 with cells of
10 m. That is at most three more than with the best limit for each of these
tables, so the limits stay.

The root does as well on land that had no part in it. The review of #90 drew 64
other basins in the same way, with cells of 30 m, four in each of 16 regions.
Half of these regions are hills and mountains. A basin there that is above the
limit is on the wrong side, and so is one of the other land that is not
(review).

| channels begin at, km2 | the limit | hills above it, of 32 | other land above it, of 32 | on the wrong side | on the wrong side of 5% for every area |
|---|---|---|---|---|---|
| 0.05 | 4% | 1 | 29 | 4 | 4 |
| 0.1 | 5% | 1 | 31 | 2 | 2 |
| 0.5 | 11% | 3 | 31 | 4 | 11 |
| 1 | 16% | 6 | 31 | 7 | 13 |

With 0.025, 0.2, 2 and 5 km2 the root puts at most five of 64 basins more on
the wrong side than the best limit for each (review). A power of 0.6 or 0.7 in
place of the root would do a little better, with 40 and 42 basins on the wrong
side in the eight rows of the first table, in place of 44 of 512 (by hand), and
with 11 and 9 in the second, in place of 17 of 256 (review). The root stays,
because it is easy to remember, and because its mistakes with a large area are
notes too many and not notes that are missing. The way of the water to the
first cell of a channel grows with the power 0.44 of the area (median of 32
basins, 0.30 to 0.56, review), so longer ways explain a part of the growth.

Most of the hills above the limit are gentle ones. With cells of 10 m they are
in every row the four basins of the Piedmont in Georgia, with 11 to 22, 19 to
31, 48 to 65 and 57 to 80% of their cells, and one to three of those in
Pennsylvania, and in the last row one in the Palouse. With cells of 30 m they
are one to three of those on the Piedmont, and in the fourth row one in the
Palouse and one in the Sierra Nevada. Cane Creek is on the Piedmont too, and it
is above the limit in each of the last six rows. The page says that such hills
have more.

The sign is one for the basin and not for a place: the cuts of 33.5 m in West
Virginia and of 10.7 m in Pennsylvania are in basins with 0.5 and 3.1% of the
cells of 30 m. So the program names every place with its deepest cut and writes
a raster of what it lowered, and `--leave` keeps a place as it is. The review
left one to three places as they are, 20 times at random. No cell was lower
there, and the share that the program gives was enough each time, where 0.0001
less was not (review).

**A place that is left is not closed.** The network comes from the filled DEM,
so a channel can cross a hollow and leave it on the other side, and DHSVM gives
it the water that comes to it there. In the 24 basins of the karst, the Sand
Hills, the potholes, the lakes of Minnesota and the land with quarries, with
cells of 30 m, 184 hollows are deeper than 5 m, and 145 of them have a channel.
From 260,805 cells the water runs into one of the 184 if only the outlet of the
basin has a channel, and with the channels of the case the water of 125,058, or
48%, stays there. A quarry in Pennsylvania, 18.8 m deep, keeps the water of 160
of 3,748 cells (review; repeated here by hand for more basins). The page says
this. The package has no key that ends a channel in such a place (PLAN.md,
section 7).

The page sent the user to the map in the report to see where the channels are.
But that map has no coordinates and does not mark where water stays, so nobody
finds a place on it by its X and Y (found by the review of #90). Now the page
names `network.gpkg` of the standard case. In the 12 basins with quarries and
on the karst 87 of 104 hollows deeper than 5 m have a channel, and the lines of
its layer `reaches` cross the same 87 (by hand).

**Lowering or raising.** A trial raised the cells behind a barrier until the
water ran off. On Cane Creek, with a slightly larger DEM, that changed 246
cells and left 0.27 mm on the ground with 308.6 mm into the channels. The page
lowers, because that changes fewer cells, and because the water does pass below
a road that crosses a valley.

**Is the way there in the field?** The lowered cells were held beside the 1/3
arc-second DEM, whose cells are 10 m (`t24_repair.py`, `--fine`). On Cane Creek
13 of the 17 are no lower than the lowest ground of that DEM in the same cell,
3 are lower by less than 0.25 m and one by 1.35 m. So they are valleys for
which a cell of 30 m is too wide. On Black Gore Creek it is 3 of the 4. The
fourth is near Vail Pass, 106.2152 W, 39.5337 N, where the cut is 5.0 m below
the ground of the finer DEM too. Something closes the valley there. Whether it
is the embankment of a road was not looked at.

**The boundary of a gauge.** The page names the NLDI of the U.S. Geological
Survey. Its first address, with `splitCatchment=true`, gave an error for each
of 30 gauges on 2026-12-31, and the one that the page has now gave a boundary
for each (review). That boundary holds all catchments above the end of the
reach on which the gauge lies (reported, from the
[page of the service](https://api.water.usgs.gov/docs/nldi/basin)). The areas
that the review got were held beside the drainage areas that the Survey
publishes (`api.waterdata.usgs.gov`, by hand): 26 of the 30 differ by less than
8%, the others by 8.5% (11180960), 9.7% (01350140), 11.6% (06746095) and 54.8%
(10172800, 16.8 km2 for 10.9). The build goes on with 26 of them, stops with 3
because the outlet is 4 to 8 cells from the end of the boundary, and with one
because only 87.5% overlap (review).

**A DEM in feet.** The repaired DEM of Cane Creek was turned into US survey
feet. The terrain of the case goes through without a message, and the slopes of
the channels are 0.0070 to 0.1976 in place of 0.0021 to 0.0602 (by hand).

**One more record in `stream.map`** for a cell of each loop also gives the
water a way out (review of M2). The page does not offer it. It changes a file
that the build wrote, so the checksums of the case no longer hold, and it
helps DHSVM alone.

**The support area.** `drop_analysis.py` with the terrain of the case names
99,000 m2 for Camp Branch and 171,000 m2 for Cane Creek, and no area between
10 and 300 cells for Black Gore Creek. The page names the method and leaves
the choice to the user. (2026-12-31: that script does not test the streams of
the method, and these numbers are wrong. The report has the test since then,
and the page names that: `constant_drop_2026_12_31.md`.)

## The mass error of a short run, and of a fine grid

Section 7 of the page builds one month. When DHSVM has run on it, the report on
the case has a line that is not passed: "The mass error of DHSVM: 0.8727%,
0.985 mm of 113 mm", where 0.1% or 0.5 mm are allowed, and part 8 says that
rounding does not explain it (found by the review). But it is rounding. In
every step DHSVM adds up the soil water of all cells, one after the other, in a
number of single precision (`Aggregate.c:148`, `153`, `data.h:629`, source).
Here the sum is near 30,000 m, and there such a number has steps of 2 mm.
`t24_mass_error.py` builds a copy of DHSVM in which that one sum is in double
precision and runs the case again.

The error is there after the first day, 1.1 mm without any rain, and does not
grow with the length of the run. In a year it is 0.08% of the precipitation,
and the report passes it.

**How far that reaches.** The rounding depends on the number of cells and on
the water in their soil, and what is allowed depends on the precipitation. So
the same basin was run on cells of 10 m as well: the 1/3 arc-second DEM,
lowered with the program of the page, `resolution: 10`, the water year 2020,
and all else as before. DHSVM took 31 minutes for it, beside other programs.
There the sum is near 270,000 m at the start, and a number of single precision
has steps of 31 mm.

| Cane Creek, lowered DEM | 30 m, October 2019 | 30 m, water year 2020 | 10 m, water year 2020 |
|---|---|---|---|
| cells | 21,675 | 21,675 | 195,232 |
| precipitation, mm | 112.9 | 1,483.0 | 1,483.2 |
| mass error of DHSVM at the end, mm | 0.985 | 1.221 | -4.528 |
| on the way, mm | 0.01 to 1.33 | 0.01 to 1.49 | -7.66 to 4.85 |
| the report on the case | not passed, 0.87% | passed, 0.08% | not passed, 0.31% |
| at the end, with the sum in double precision, mm | 0.001 | 0.017 | -0.079 |
| the largest on the way, mm | 0.002 | 0.019 | 0.079 |
| flow of every reach, and the state at the end | the same, byte for byte | the same, byte for byte | the same, byte for byte |

So a year is long enough for this basin on cells of 30 m, but not much less.
Had the run ended sooner, the report would pass every end from August 22 on. On
cells of 10 m it would pass no more than 28% of the ends in the last three
months of the year. To be sure of it that run needs 7,700 mm of rain, a little
more than five such years. A basin nine times as large needs as much on cells
of 30 m, and a basin with less rain needs more time (from the numbers above,
not run).
The page says this and names the script that takes the rounding of this sum
out. In the second of the new systems above, with GCC 15 and in a new shell,
the script took 37 s for the month and gave the same numbers. What is left with
the exact sum has to be within the limit of the report. It is small, but it
does grow with the time, because DHSVM has other numbers in single precision:
in the run with cells of 10 m it comes above 0.1 mm in the fifteenth month
(review), and in three years of Arrowwood to 0.25 mm
(`end_to_end_2026_12_28.md`).

Later on the same day the report learned to take this rounding out itself
before it judges, and that of the precipitation too
(`mass_error_2026_12_31.md`). So it passes the month above, and of the year on
cells of 10 m the 0.08 mm of the table are left. The page says that now, and
names the script no longer.

What is left can be water that was lost as well, as long as it is less than the
report allows. The script said all the same that no water is lost (found by the
review of #90). A DHSVM that was changed to lose a little water of the top
layer in every step shows it: in the month it has a mass error of 0.605 mm,
which the report does not pass, and with the exact sum -0.310 mm. So the script
now says how much is left and that the report allows it, and no more than that.
It fails with a larger loss, -1.667 mm with the exact sum, and where one bit of
the state at the end is another one (all by hand).

## EF5 beside another program

EF5 takes a thread for each core, and the threads wait for each other after
every loop over the cells (`KinematicRoute.cpp:216-232`, source). The water
year 2020 of Cane Creek on 4 cores, `ef5 control.txt`, by hand:

| | time, s |
|---|---|
| alone | 20 |
| alone, `OMP_NUM_THREADS=1` | 43 |
| beside a DHSVM | 144 |
| beside a DHSVM, `OMP_NUM_THREADS=1` | 44 |
| beside a DHSVM, `OMP_NUM_THREADS=3` | 22 |
| two at once | stopped after 305, when each had done 14 of 366 days |
| two at once, each with `OMP_NUM_THREADS=2` | 28 |

The flow at the outlet is the same in all of them, to the six decimals that
EF5 writes. EF5 adds to `output/discharge.csv` where that file is there already
(`Simulator.cpp:1090`, source; run), so a second run in the same folder leaves
each time in it twice. The report on the case does not pass such a table, and
the page tells its reader to delete the file first.

## The page about models

`tests/test_docs.py` puts the code of the page into a copy of the package. The
five tests that the page has pass there. A case with the terrain of Camp
Branch, `capacity_mm: 30` and one day of 51.5 mm is built, and the bucket runs
from the files that were written: 174,598.504 m3 of rain, 72,890.637 m3 of
flow and 101,707.866 m3 left, which add up within 0.001 m3. By hand: 3 mm have
fallen before the hour with 40 mm, 13 of the 43 mm do not fit, and neither do
the 8.5 mm after it, so 21.5 of 51.5 mm run off, 41.7%.

What the page says about the rest of the package was seen in such a copy.
Without its own branch in `_settings_of` a third model ends `validate` with a
traceback, because the function takes every model but DHSVM for EF5.
`casewright report` passes over a third model, and ends with a `KeyError` if a
file of its folder was changed after the build (`report/look.py`, `altered`).
Neither matters for the two models that are there.

The checklist at the end of the page asks for all tests of the package. With
the bucket put into the repository itself, and not into a copy, two of them
fail (review; repeated here): one of `tests/test_dhsvm_input.py` expects the
message that names the two models, and `test_the_model_of_the_page_works` puts
the same lines in again. The page now says what to do with both.

## Not shown

- macOS, Windows, and Linux other than Ubuntu. The settings for the compilers
  were tried on Debian 13 (review), the first two lines of the page were not.
- A computer that is not a container.
- StreamStats, which the page names for a boundary. What it says of it is from
  its own page (reported). The NLDI was asked in the review; this sandbox does
  not reach it.
- The numbers of the Chiwawa in sections 5, 8 and 9 of the page: what AORC
  lacks there, how long the start is seen, what the default conifers use, and
  what the sunlight of flat ground is worth. They are those of T23 (issue #83),
  and none of its runs was repeated here. Each was looked up in the record of
  T23, and those of the flow and the smallest and the largest year of AORC,
  734.6 and 1,751.0 mm, were computed again from its tables (by hand). The 424
  and 485 mm that two basins nearby evaporate are table 2 of USGS SIR
  2007-5007, 16.7 and 19.1 inches (reported).
- What terrain shading (slope, aspect and shadows) is worth in a basin other
  than the Chiwawa. The page had other numbers of T23 for this at first. They
  came from three mistakes in PNNL's example, late weather, old snow and maps
  that lose a tenth of the sunlight, and T23 ran the 22 years again with all
  three put right. From the daily flows of these runs, `E_right_maps` and
  `E_mended_no_shading`, without the shading against with it: the year -0.65%,
  in single years -0.32 to -1.46%; May -0.06%, in single years -3.4 to 4.3%;
  the highest 1% of the days 2.64%, and the four highest days of single years
  -6.1 to 11.7%; the daily efficiency beside the gauge 0.480 and 0.501 (by
  hand). The 8 to 10% at 30 km2 are -7.66 and -9.71%, the second year with two
  sets of maps, from the tables of pull request #88.
- What the size of a cell does to the flow. In the water year 2020, from a cold
  start each, 392 mm went into the channels of Cane Creek with cells of 10 m
  and 310 mm with cells of 30 m, and 936 and 938 mm evaporated (run). The soil
  had 150 and 237 mm more water at the end than at the start. The finer DEM is
  steeper, 0.072 in the mean for 0.061 (by hand), and that lets water run
  faster through the soil. Whether this is the whole reason, and how much of it
  is left in later years, was not looked at.
- Whether a reader understands the page. The script types what is there; it
  does not get lost.
