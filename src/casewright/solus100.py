"""Sand, silt and clay of SOLUS100, fetched for the grid of a case.

SOLUS100 is the 100 m soil map of the conterminous United States by USDA-NRCS:

    Nauman, T.W., Kienast-Brown, S., Roecker, S.M., Brungard, C., White, D.,
    Philippe, J., Thompson, J.A. (2024): Soil landscapes of the United States
    (SOLUS): developing predictive soil property maps of the conterminous
    United States using hybrid training sets. Soil Science Society of America
    Journal, doi:10.1002/saj2.20769.

It has a file of the whole country for each property and depth, about 0.4 GB
each. Only the part under the grid is read, from 18 of them, and kept in the
cache folder (downloads.py).

What the files hold, in 15.0 million cells of 62 blocks spread over the
country (docs/audit/solus100_2026_12_27.md): sand, silt and clay as whole
percent of the mass at 0, 5, 15, 30, 60, 100 and 150 cm. The three add up to
100 wherever they have a value, and they have one at the same places. There is
none on open water and below bedrock, and at 5 cm none in one cell of 2,000
that has values above and below.

The mean from 0 to 100 cm takes the values to change in a straight line from
one depth to the next, so each depth counts by half the soil between its two
neighbours. A depth without a value takes that of the nearest depth above, and
the surface that of the first depth below.
"""

import time
from dataclasses import dataclass

import numpy as np
import rasterio
from rasterio.crs import CRS
from rasterio.errors import RasterioError
from rasterio.transform import Affine
from rasterio.windows import Window, transform

from casewright.downloads import TRIES, DownloadError, about, kept
from casewright.grid import window_under
from casewright.standard_case import Source

# The edition that the product's metadata names, and the md5 of its files: of
# sand, silt and clay in turn, each from the surface down. The metadata is
# SOLUS100_metadata_pub.html at the same address (read on 2026-12-27).
VERSION = "v100.2024.1"
ADDRESS = "https://storage.googleapis.com/solus100pub/"
MD5 = {
    "sandtotal_0_cm_p.tif": "d7eabed87e5f25d7eb2d0871e53607a3",
    "sandtotal_5_cm_p.tif": "97ce650f81399592f6ea3ad3eff62e5d",
    "sandtotal_15_cm_p.tif": "972009728b6f6bab3967a9b0240a1632",
    "sandtotal_30_cm_p.tif": "a6cb43a080c57ed5a0e5d50120385d56",
    "sandtotal_60_cm_p.tif": "5e006329a251aae00bfafc6707aa866f",
    "sandtotal_100_cm_p.tif": "99ffedfd6f9e0767864b6a1e3178f580",
    "silttotal_0_cm_p.tif": "794c5684580786e9ac63f528d997a5f2",
    "silttotal_5_cm_p.tif": "2f02087b9845ab65741c84bedc0290d9",
    "silttotal_15_cm_p.tif": "23af524b0adb9c54037c8286d59ebf79",
    "silttotal_30_cm_p.tif": "353f36d7fb1e906fb586466ed7d25b5b",
    "silttotal_60_cm_p.tif": "fa030238cf663a0f17930bf36e2a38a6",
    "silttotal_100_cm_p.tif": "d5485c9ad85c4249fee0db308a46fa7b",
    "claytotal_0_cm_p.tif": "00c78db31762797f83fc70d7f9117e60",
    "claytotal_5_cm_p.tif": "d62a7c65cee285ce54e07213e78c792b",
    "claytotal_15_cm_p.tif": "d7dc27c79f5e5d6bec7114b6107eeae4",
    "claytotal_30_cm_p.tif": "2a79437a63cd70c7471d4da8d9f949fb",
    "claytotal_60_cm_p.tif": "403a5c0e59390c09afc4872fd147c26a",
    "claytotal_100_cm_p.tif": "eaf15f5e69782053554caec96c0ee502",
}
TITLE = ("SOLUS100, Soil Landscapes of the United States 100 m (USDA-NRCS): "
         "sand, silt and clay")
LICENCE = ("public domain; USDA-NRCS asks to be named as the source of what "
           "is made from it")

DEPTHS = (0, 5, 15, 30, 60, 100)        # cm
# What each depth counts in the mean, of 200: the way in cm from the depth
# above it to the one below, and at both ends to the end.
WEIGHTS = (5, 15, 25, 45, 70, 40)

# How a layer is laid out.
MAP_CRS = CRS.from_epsg(5070)
MAP = Affine(100, 0, -2540000, 0, -100, 3258000)
SHAPE = (31390, 49810)
NO_VALUE = 255
KEPT = "layers.tif"
# s without a byte from the server before GDAL gives a request up; it makes up
# to four of them in one try to read a layer
SILENT = 20


@dataclass(frozen=True)
class Texture:
    """Sand, silt and clay under a grid, on the cells of SOLUS100."""

    values: np.ndarray      # (3, rows, cols), %, NaN where there is no value
    # (depth, rows, cols): the depth took the value of another
    lacking: np.ndarray
    transform: Affine
    crs: CRS
    source: Source


def texture(grid, cache):
    """The mean of sand, silt and clay from 0 to 100 cm under ``grid``; what
    is not in the folder ``cache`` yet is fetched into it."""
    window = window_under(grid, MAP_CRS, MAP, SHAPE)
    if window is None or (window.height, window.width) == SHAPE:
        raise DownloadError("the grid does not lie on the map of SOLUS100, "
                            "which covers the conterminous United States")
    found = kept(cache, "solus100", {
        "version": VERSION, "address": ADDRESS, "layers": list(MD5),
        "rows": [window.row_off, window.row_off + window.height],
        "columns": [window.col_off, window.col_off + window.width]},
        lambda folder: _fetch(window, folder))
    with rasterio.open(found.folder / KEPT) as src:
        values = src.read().reshape(3, len(DEPTHS), *src.shape)
        where = src.transform
    means, lacking = mean_to_100_cm(values)
    md5 = {name: said["md5"] for name, said in found.record["server"].items()}
    return Texture(means, lacking, where, MAP_CRS, Source(
        TITLE, VERSION if md5 == MD5 else f"not {VERSION}: the server had "
        f"other files on {found.day}", LICENCE, ADDRESS, found.day,
        found.record["files"][KEPT],
        {name: f"md5:{value}" for name, value in md5.items()}))


def mean_to_100_cm(values):
    """The mean of sand, silt and clay from the surface to 100 cm, in %.

    ``values`` is (3, depths, rows, cols) as the files hold it. Returns the
    means, NaN where no depth has a value, and where a depth took the value of
    another, as (depths, rows, cols).
    """
    values = values.astype("int16")
    empty = (values == NO_VALUE).any(axis=0)
    wrong = (~empty & (values.sum(axis=0) != 100)).any(axis=0)
    if wrong.any():
        raise DownloadError(
            f"SOLUS100: in {int(wrong.sum())} of {wrong.size} cells under "
            "the grid sand, silt and clay do not add up to 100")
    lacking = empty & ~empty.all(axis=0)
    last = len(DEPTHS) - 1
    for depth, other in [(i, i - 1) for i in range(1, last + 1)] \
            + [(i, i + 1) for i in reversed(range(last))]:
        take = empty[depth] & ~empty[other]
        values[:, depth, take] = values[:, other, take]
        empty[depth] &= ~take
    # whole numbers up to the last step, so that a mean on the limit of a
    # texture class is exact
    means = np.tensordot(np.array(WEIGHTS, "int16"), values, (0, 1)) / 200
    means[:, empty.all(axis=0)] = np.nan
    return means, lacking


def _fetch(window, folder):
    """Read ``window`` of every layer from the server into one file in
    ``folder``; return what the server says about each layer."""
    said, bands = {}, []
    with rasterio.Env(**_gdal()):
        for name in MD5:
            said[name] = about(ADDRESS + name)
            bands.append(_read(name, said[name]["generation"], window))
    with rasterio.open(
            folder / KEPT, "w", driver="GTiff", count=len(bands),
            height=window.height, width=window.width, dtype="uint8",
            nodata=NO_VALUE, crs=MAP_CRS, transform=transform(window, MAP),
            compress="deflate") as out:
        for band, (name, values) in enumerate(zip(MD5, bands), start=1):
            out.write(values, band)
            out.set_band_description(band, name.removesuffix(".tif"))
    return said


def _gdal():
    """How GDAL reads a layer from the server. It looks for no other files
    beside it and asks a busy server again. Where nothing comes it would wait
    without end, so it gives up after a while; and it keeps nothing of what
    came in its memory, or the next try would get the same half again."""
    return {"GDAL_DISABLE_READDIR_ON_OPEN": "EMPTY_DIR",
            "CPL_VSIL_CURL_ALLOWED_EXTENSIONS": ".tif",
            "CPL_VSIL_CURL_NON_CACHED": f"/vsicurl/{ADDRESS}",
            "GDAL_HTTP_MAX_RETRY": str(TRIES - 1),
            "GDAL_HTTP_RETRY_DELAY": "1",
            "GDAL_HTTP_CONNECTTIMEOUT": str(SILENT),
            "GDAL_HTTP_LOW_SPEED_TIME": str(SILENT),
            "GDAL_HTTP_LOW_SPEED_LIMIT": "1"}       # bytes per second


def _read(name, generation, window):
    """``window`` of a layer, of the version of the file that ``generation``
    names: the server refuses it once the file has another. A server that
    stops sending is asked again."""
    address = f"{ADDRESS}{name}"
    version = f"?generation={generation}" if generation else ""
    for _ in range(TRIES):
        begun = time.monotonic()
        try:
            with rasterio.open(f"/vsicurl/{address}{version}") as src:
                if (src.crs and src.crs.to_epsg(), src.transform, src.shape,
                        src.dtypes, src.nodata) == (
                        MAP_CRS.to_epsg(), MAP, SHAPE, ("uint8",), NO_VALUE):
                    return src.read(1, window=Window(*window.flatten()))
            said = f"is not laid out as SOLUS100 {VERSION} is"
        except RasterioError as exc:
            said = exc
        # where GDAL gave up it does not always say so: a layer without its
        # head looks like one of another layout
        if time.monotonic() - begun < SILENT:
            raise DownloadError(f"{address}: {said}")
    raise DownloadError(
        f"{address}: the server does not answer, or stops half way, in "
        f"{TRIES} tries of {SILENT} s or more; the last: {said}")
