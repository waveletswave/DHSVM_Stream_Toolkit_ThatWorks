# The user guide, followed on a new computer (T24, issue #84), 2026-12-30

`casewright` 0.1.0.dev0 at the commit of this record, wader `ca3fdf2`,
DHSVM-PNNL `e6f333d`, EF5 `ac5b513`. Pages: `docs/quick_start.md` and
`docs/adding_a_model.md`. Scripts: `t24_quick_start.py`, `t24_repair.py` and
`t24_boundary.py` in `scripts/acceptance/`; tables in
`quick_start_2026_12_30/`. Public data only.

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
| 1. install | 85 | 77 |
| 2. build DHSVM, install wader | 11 | 9 |
| 3. a first case: build with downloads, wader, one year of DHSVM | 75 | 74 |
| 4. the report | 3 | 2 |
| 5. a second case from the state of the first | 31 | 29 |
| 6. build EF5, a case for both models, one year of each | 110 | 126 |
| 7. a basin of one's own | 36 | 33 |
| all | 351 | 350 |

4 cores, 15 GB of memory, in a data centre, so the downloads are fast. Python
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

The walk of the table on Ubuntu 24.04 came before the last change of
`lower_dem.py`, which no longer touches the cell behind the outlet. It was
repeated in one more new system from the commit `3bc6da5`, whose commands are
those of the final page. Again all came out as shown, in 378 s beside other
runs on the same computer.

A first walk, by an earlier version of the page, found four boxes that did not
show what comes out: the number of checks in two reports, the water balance
that DHSVM puts on the screen, and the numbers of the second basin, which had
been made with a slightly larger DEM. No command failed.

## Compilers

| system | CMake | GCC | DHSVM as it is written | EF5 as it is written |
|---|---|---|---|---|
| Ubuntu 24.04 | 3.28.3 | 13.3.0 | builds | builds |
| Ubuntu 24.04 with its package `gcc-14` | 3.28.3 | 14.2.0 | GCC stops at a function without a type and at one that is not declared (`DHSVM/program/fixroads.c:18`, `:48`), and where a pointer is set from a number (`DHSVM/sourcecode/DHSVMChannel.c:107`, the classes of roads, the misplaced parenthesis in PLAN.md section 4) | not tried |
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
| `lower_dem.py` | 172 cells lower, 8 by more than 1 m, at most 2.08 m | 174 cells lower, 34 by more than 1 m, at most 9.01 m |
| second build | stops: SOLUS100 has no value in 79 cells | stops: SOLUS100 has no value in 115 cells |
| third build, `missing_in_basin: nearest` | 21,677 cells, 108 reaches | 35,959 cells, 351 reaches |

So a user meets both stops at once on a basin that nobody has prepared, and
the page leads through them. The basin can change by a few cells after the
repair. On Black Gore Creek it lost 109, because the outlet moved up by one
cell. The river takes another cell there now, and what drains to that one
overlaps the polygon by 97.93% and not by 97.92%.

**What the repair is worth** (`t24_repair.py`, `repair.csv`): Cane Creek in the
water year 2020, from a cold start, with the DEM as it is (and
`max_stranded_share: 0.03`) and with the lowered one.

| | as it is | lowered |
|---|---|---|
| errors of wader | 11, `DHSVM-NET-014` | 0 |
| precipitation, mm | 1,483.05 | 1,483.05 |
| into the channels, mm | 302.7 | 309.7 |
| left on the ground at the end, mm | 7.46 | 0.27 |
| mass error, mm | 1.22 | 1.22 |

**Lowering or raising.** A first version raised the cells behind a barrier
until the water ran off. In a trial on Cane Creek, with a slightly larger DEM,
that changed 246 cells and left 0.27 mm on the ground with 308.6 mm into the
channels; lowering changed 171 and gave 0.27 and 309.6 mm. The page lowers. It
changes fewer cells, and where a road crosses a valley the water does pass
below it.

**Is the way there in the field?** The lowered cells were held beside the 1/3
arc-second DEM, whose cells are 10 m (`t24_repair.py`, `--fine`). On Cane Creek
156 of the 172 are no lower than the lowest ground of that DEM in the same
cell, and 15 more are lower by less than 0.5 m. So they are valleys for which a
cell of 30 m is too wide. On Black Gore Creek it is 84 and 87 of 174. The
other three are at one place near Vail Pass, 106.2152 W, 39.5337 N, where the
cut is 2.6 to 7.0 m below the ground of the finer DEM too. Something closes
the valley there. Whether it is the embankment of a road was not looked at.

**One more record in `stream.map`** for a cell of each loop also gives the
water a way out (review of M2). The page does not offer it. It changes a file
that the build wrote, so the checksums of the case no longer hold, and it
helps DHSVM alone.

**The support area.** `drop_analysis.py` with the terrain of the case names
99,000 m2 for Camp Branch and 171,000 m2 for Cane Creek, and no area between
10 and 300 cells for Black Gore Creek. The page names the method and leaves
the choice to the user.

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

## Not shown

- macOS, Windows, and Linux other than Ubuntu.
- The two services that the page names for a boundary, StreamStats and the
  NLDI. What it says of them is from their own pages (reported). Neither was
  used here.
- The numbers of the Chiwawa in sections 5, 8 and 9 of the page: what AORC
  lacks there, how long the start is seen, and what the shadows do. They are
  those of T23 (issue #83) and were not measured again here. Each was looked up
  in the record of T23, and those of the flow were computed again from its
  tables (by hand).
- Whether a reader understands the page. The script types what is there; it
  does not get lost.
