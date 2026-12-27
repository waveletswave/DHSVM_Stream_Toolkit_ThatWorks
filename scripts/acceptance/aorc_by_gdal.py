"""What the bucket of AORC holds, read with GDAL alone.

    $CB_GDAL_PYTHON scripts/acceptance/aorc_by_gdal.py REQUEST ANSWER

t15_aorc.py compares the numbers of the package with these. The two share no
code: GDAL has a reader of Zarr of its own, which fetches and unpacks the
pieces, and the hours and the cells are looked up here in the axes of the
store. This file is run by the Python that has the bindings of GDAL: rasterio
would show each hour as a band, and needs a quarter of a minute to open a
variable of a year.

REQUEST is a JSON file with

    year                the store
    variables           their names in it
    first, last         hours, both with them, in seconds since 1970, UTC
    lats, lons          the cells, in degrees; the nearest one is taken

ANSWER is a NumPy file (npz) with `time`, the hours that the store has, and
each variable as (hour, cell) in its unit, NaN where it has no value.
"""

import json
import sys

import numpy as np
from osgeo import gdal

BUCKET = "https://noaa-nws-aorc-v1-1-1km.s3.amazonaws.com"
NO_VALUE = -32767
# room for a year of a variable, unpacked, in up to four blocks of the bucket
AT_ONCE = ["NUM_THREADS=16", f"CACHE_SIZE={61 * 2 * 144 * 128 * 256 * 4}"]
SETTINGS = {"GDAL_HTTP_MAX_RETRY": "5", "GDAL_HTTP_RETRY_DELAY": "1",
            "GDAL_DISABLE_READDIR_ON_OPEN": "EMPTY_DIR",
            "CPL_VSIL_CURL_CHUNK_SIZE": "1048576"}


def read(year, variables, first, last, lats, lons):
    store = gdal.OpenEx(f'ZARR:"/vsicurl/{BUCKET}/{year}.zarr/"',
                        gdal.OF_MULTIDIM_RASTER).GetRootGroup()

    def axis(name):
        array = store.OpenMDArray(name)
        array.AdviseRead(options=AT_ONCE)
        return array.ReadAsArray()
    time = axis("time")
    hours = np.flatnonzero((time >= first) & (time <= last))
    rows, cols = (np.abs(axis(name)[:, None] - np.array(places)).argmin(
        axis=0) for name, places in (("latitude", lats), ("longitude", lons)))
    start = [int(v.min()) for v in (hours, rows, cols)]
    count = [int(np.ptp(v)) + 1 for v in (hours, rows, cols)]
    found = {"time": time[hours]}
    for name in variables:
        array = store.OpenMDArray(name)
        array.AdviseRead(start, count, options=AT_ONCE)
        block = array.ReadAsArray(start, count)[
            :, rows - start[1], cols - start[2]]
        found[name] = np.where(block == NO_VALUE, np.nan,
                               block * array.GetScale())
    return found


if __name__ == "__main__":
    gdal.UseExceptions()
    for key, value in SETTINGS.items():
        gdal.SetConfigOption(key, value)
    with open(sys.argv[1]) as request:
        np.savez(sys.argv[2], **read(**json.load(request)))
