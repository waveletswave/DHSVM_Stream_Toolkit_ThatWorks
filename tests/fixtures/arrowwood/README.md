# Arrowwood, unclipped

- `dem.tif`: 95 x 112 cells of 28.158 m, EPSG:32617: the grid of the present
  case of Arrowwood, 55 x 72 cells, with 20 more cells on every side. Cut from
  the USGS 3DEP 1 arc-second tile `USGS_1_n36w084_20220725.tif` (public
  domain, sha256 `8c494f4e..`), downloaded on 2026-12-28 from
  `https://prd-tnm.s3.amazonaws.com/StagedProducts/Elevation/1/TIFF/historical/n36w084/`,
  the tile of `../camp_branch/`.

Row and column numbers here are 20 larger than in the present case. Its mouth,
(53, 41) there, is (73, 61) here.

Made with GDAL 3.8.4. The first command lays the tile on the grid of
`../camp_branch/dem.tif`, on which the corner of Arrowwood is in row 3250 and
column 1555:

```bash
gdalwarp -t_srs EPSG:32617 -r bilinear -dstnodata -9999 \
  -te 226044.3222058704 3874684.6334702666 319894.06994322257 3988301.11475446 \
  -ts 3333 4035 USGS_1_n36w084_20220725.tif tile_utm.tif
gdal_translate -srcwin 1535 3230 112 95 -co COMPRESS=DEFLATE \
  tile_utm.tif dem.tif
```

On the 2,870 basin cells of the present case it differs from the DEM of that
case by 0.15 m on average and 0.85 m at most.
