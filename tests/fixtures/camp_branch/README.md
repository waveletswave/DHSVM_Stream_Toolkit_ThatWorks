# Camp Branch, unclipped

- `dem.tif`: 114 x 122 cells of 28.158 m, EPSG:32617: the grid of
  `standalone_CA/tests/fixtures/CA_28m/elev_clipped.tif` with 20 more cells
  on every side. Cut from the USGS 3DEP 1 arc-second tile
  `USGS_1_n36w084_20220725.tif` (public domain, sha256 `8c494f4e..`),
  downloaded on 2026-12-26 from
  `https://prd-tnm.s3.amazonaws.com/StagedProducts/Elevation/1/TIFF/historical/n36w084/`.
- `basin.geojson`: the outline of the cells with data in `elev_clipped.tif`.

Row and column numbers here are 20 larger than on the clipped grid. The
mouth, (68, 68) there, is (88, 88) here, at x 268520.3, y 3894493.6.

Made with GDAL 3.8.4:

```bash
gdalwarp -t_srs EPSG:32617 -r bilinear \
  -te 226044.32220 3874684.63361 319894.06991 3988301.11475 -ts 3333 4035 \
  USGS_1_n36w084_20220725.tif tile_utm.tif
gdal_translate -srcwin 1420 3243 122 114 -co COMPRESS=DEFLATE \
  tile_utm.tif dem.tif
```

On the 4,334 basin cells it differs from `elev_clipped.tif` by 0.16 m on
average and 0.80 m at most. How the original tile was reprojected is not
recorded, so the last decimals cannot be repeated.
