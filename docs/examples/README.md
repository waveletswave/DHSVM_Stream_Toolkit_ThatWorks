# Files for the quick start

[`docs/quick_start.md`](../quick_start.md) uses these three.

- `cane_creek.geojson` stands for the boundary that a user brings. It is the
  basin above gauge 02096846 of the U.S. Geological Survey, Cane Creek near
  Orange Grove in North Carolina, from the 1/3 arc-second DEM of 3DEP (public
  domain). `scripts/acceptance/t24_boundary.py` made it and begins with the
  commands. The Survey gives 7.54 square miles for this gauge, which are
  19.53 km2; the outline has 19.57.
- `lower_dem.py` opens a way out of the places of a DEM where DHSVM would
  leave water on the ground. It lowers the cells from each place down to the
  first channel, as few and as little as will do, and names every place with
  its deepest cut. `--leave X Y` keeps a place as it is, such as a sinkhole.
  It writes a new DEM, and beside it a raster of how far each cell was
  lowered, and overwrites no file. At its end it prints the section `dem` for
  the new DEM, with the tiles and days of the map that it was made of. It is
  not a part of the package, which changes no DEM.
- `monthly_runoff.py` prints the runoff of runs of DHSVM in mm for each month.

`tests/test_docs.py` runs both programs.
